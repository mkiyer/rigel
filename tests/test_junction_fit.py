"""``rigel.junction_fit`` — orientation, channel liveness, and simplex-barrier robustness.

Independent junctions carry the protocol orientation: one deep reversed junction must neither switch off the
strand channel nor invert the library protocol, whether the table is clean or diluted by shallow artifacts.
Outlier-driven hijacks, unresolved ties at any depth ratio, and genuinely unstranded tables keep the strand
channel dead, ``strand_fit_summary`` stays consistent with ``fit_strand_balance``, and the interior
log-barrier solver stays finite and non-singular up to the simplex boundary.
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

    @pytest.mark.parametrize(
        "extra_n2",
        [
            [(Strand.POS, 1, 1)] * 5,
            [(Strand.POS, 2, 0)],
            [(Strand.POS, 2, 0)] * 2 + [(Strand.POS, 1, 1)] * 4 + [(Strand.POS, 0, 2)],
        ],
    )
    def test_shallow_poisson_mixed_falls_back_to_depth_one_binomial(self, extra_n2):
        """A shallow stranded depth-1 table with a few uninformative n==2 rows stays live at ~0.59."""
        table = _table([(Strand.POS, 1, 0)] * 295 + [(Strand.POS, 0, 1)] * 205 + extra_n2)
        fit = fit_junction_strand(table.n_sense, table.depth)
        model = StrandModel.from_sj_table(table)
        balance = fit_strand_balance(StrandModels(exonic_spliced=model))

        assert fit.live is True
        assert fit.kappa == pytest.approx(295 / 500, abs=0.01)
        assert balance.live is True
        assert model.p_r1_sense == pytest.approx(295 / 500, abs=0.01)

    def test_abundant_depth_one_artifacts_do_not_kill_stranded_n2_table(self):
        """100,000 balanced depth-1 gDNA artifacts cannot suppress 300 genuine (18, 2) junctions."""
        table = _table(
            [(Strand.POS, 18, 2)] * 300
            + [(Strand.POS, 1, 0)] * 50_000
            + [(Strand.POS, 0, 1)] * 50_000
        )
        fit = fit_junction_strand(table.n_sense, table.depth)
        model = StrandModel.from_sj_table(table)
        balance = fit_strand_balance(StrandModels(exonic_spliced=model))

        assert fit.live is True
        assert fit.kappa == pytest.approx(0.90, abs=1e-3)
        assert fit.by_junction is not None
        assert fit.by_junction[0] > fit.by_junction[2]
        assert fit.by_junction == pytest.approx((1.0, 0.0, 0.0), abs=1e-4)
        assert balance.live is True
        assert model.p_r1_sense == pytest.approx(0.90, abs=1e-3)

    @pytest.mark.parametrize("with_deep_reversed", [False, True])
    def test_abundant_depth_one_artifacts_with_deep_clean_genuine_and_optional_reversed(
        self, with_deep_reversed
    ):
        """1,000 genuine (100, 0) junctions survive 100,000 balanced depth-1 artifacts, with or without a
        200k-read reversed junction."""
        rows = (
            [(Strand.POS, 100, 0)] * 1_000
            + [(Strand.POS, 1, 0)] * 50_000
            + [(Strand.POS, 0, 1)] * 50_000
        )
        if with_deep_reversed:
            rows.append((Strand.POS, 20_000, 180_000))
        table = _table(rows)
        fit = fit_junction_strand(table.n_sense, table.depth)
        model = StrandModel.from_sj_table(table)
        balance = fit_strand_balance(StrandModels(exonic_spliced=model))

        assert fit.live is True
        assert fit.by_junction is not None
        assert fit.by_junction[0] > fit.by_junction[2]
        assert fit.by_junction[0] > 0.99
        assert balance.live is True
        if with_deep_reversed:
            # 3-class mixture shares kappa across genuine (0/100k minor) and reversed (20k/200k minor) -> ~0.9333
            assert fit.kappa == pytest.approx(1.0 - 20_001 / 300_002, abs=1e-3)
            assert model.p_r1_sense == pytest.approx(1.0 - 20_001 / 300_002, abs=1e-3)
        else:
            assert fit.kappa == pytest.approx(1.0 - 1 / 100_002, abs=1e-4)
            assert model.p_r1_sense == pytest.approx(1.0, abs=1e-4)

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
            # Pooled counts look stranded (1000/3000), so StrandModel falls back to 0.5 instead of pooled.
            assert model.p_r1_sense == 0.5

    @pytest.mark.parametrize("d1_row", [(Strand.POS, 1, 0), (Strand.POS, 0, 1)])
    def test_polarized_n2_tie_does_not_fall_back_to_depth_one(self, d1_row):
        """A polarized n>=2 tie strongly rejects Bin(n, 0.5) and must stay dead regardless of n==1 orientation."""
        table = _table(
            [(Strand.POS, 9, 1)] * 1_000 + [(Strand.POS, 100, 900)] * 1_000 + [d1_row] * 1_000
        )
        fit = fit_junction_strand(table.n_sense, table.depth)
        model = StrandModel.from_sj_table(table)
        models = StrandModels(exonic_spliced=model)
        balance = fit_strand_balance(models)
        summary = strand_fit_summary(models)

        assert fit.live is False
        assert fit.kappa == 0.5
        assert balance.live is False
        assert model.p_r1_sense == 0.5
        assert summary["strand_live"] is False
        assert summary["kappa"]["genuine"] == 0.5
        assert summary["junction_classes"] == {"by_junction": None, "by_fragment": None}

    @pytest.mark.parametrize("n_agree", [0, 1, 2, 10, 50])
    @pytest.mark.parametrize("sense_protocol", [True, False])
    def test_agreeing_singletons_preserve_single_deep_junction_channel(
        self, n_agree, sense_protocol
    ):
        """1×(100, 0) stays live as 1, 2, 10, 50 agreeing singletons are added (and antisense mirror)."""
        deep_row = (Strand.POS, 100, 0) if sense_protocol else (Strand.POS, 0, 100)
        agree_row = (Strand.POS, 1, 0) if sense_protocol else (Strand.POS, 0, 1)
        table = _table([deep_row] + [agree_row] * n_agree)
        fit = fit_junction_strand(table.n_sense, table.depth)
        model = StrandModel.from_sj_table(table)
        balance = fit_strand_balance(StrandModels(exonic_spliced=model))

        total_reads = 100 + n_agree
        expect_kappa = (
            (total_reads + 1.0) / (total_reads + 2.0)
            if sense_protocol
            else 1.0 / (total_reads + 2.0)
        )
        assert fit.live is True
        assert fit.kappa == pytest.approx(expect_kappa, abs=1e-6)
        assert fit.n_total == pytest.approx(float(total_reads), abs=1e-6)
        assert balance.live is True
        assert balance.n_observations == total_reads
        assert balance.rna_sense_frac == pytest.approx(expect_kappa, abs=1e-6)

    @pytest.mark.parametrize(
        "rows",
        [
            [(Strand.POS, 100, 0), (Strand.POS, 0, 1)],
            [(Strand.POS, 0, 100), (Strand.POS, 1, 0)],
            [(Strand.POS, 100, 0)] + [(Strand.POS, 1, 0)] * 1_000 + [(Strand.POS, 0, 1)] * 1_000,
            [(Strand.POS, 0, 100)] + [(Strand.POS, 1, 0)] * 1_000 + [(Strand.POS, 0, 1)] * 1_000,
        ],
    )
    def test_opposing_or_balanced_singletons_do_not_confirm_single_deep_junction(self, rows):
        table = _table(rows)
        fit = fit_junction_strand(table.n_sense, table.depth)
        model = StrandModel.from_sj_table(table)
        balance = fit_strand_balance(StrandModels(exonic_spliced=model))

        assert fit.live is False
        assert fit.kappa == 0.5
        assert balance.live is False

    @pytest.mark.parametrize(
        "even_rows",
        [
            [(Strand.POS, 500_000, 500_000)],
            [(Strand.POS, 1, 1)] * 500_000,
            [(Strand.POS, 5, 5)] * 100_000,
        ],
    )
    def test_two_sense_singletons_beside_one_million_even_reads_stay_dead(self, even_rows):
        """Fallback to 1-class Binomial pools all rows so 2×(1,0) beside 1,000,000 even reads stays dead."""
        table = _table([(Strand.POS, 1, 0)] * 2 + even_rows)
        fit = fit_junction_strand(table.n_sense, table.depth)
        model = StrandModel.from_sj_table(table)
        balance = fit_strand_balance(StrandModels(exonic_spliced=model))

        assert fit.live is False
        assert fit.kappa == 0.5
        assert balance.live is False
        assert strand_discriminability(balance.rna_sense_frac, balance.n_observations) == 0.0

    @pytest.mark.parametrize("deep_per_strand", [500, 500_000])
    @pytest.mark.parametrize("sense", [0, 100, 900, 1000])
    def test_balanced_deep_site_preserves_strong_singleton_evidence(self, deep_per_strand, sense):
        table = _table(
            [(Strand.POS, deep_per_strand, deep_per_strand)]
            + [(Strand.POS, 1, 0)] * sense
            + [(Strand.POS, 0, 1)] * (1000 - sense)
        )
        fit = fit_junction_strand(table.n_sense, table.depth)
        balance = fit_strand_balance(StrandModels(exonic_spliced=StrandModel.from_sj_table(table)))
        assert fit.live and balance.live
        assert fit.n_sense == sense
        assert balance.n_observations == fit.n_total == 1000
        assert balance.channel_kappa == pytest.approx((sense + 1) / 1002)
        assert fit.by_junction == pytest.approx((1000 / 1001, 1 / 1001, 0))
        total = 1000 + 2 * deep_per_strand
        assert fit.by_fragment == pytest.approx((1000 / total, 2 * deep_per_strand / total, 0))

    def test_shallow_and_deep_rows_still_pool_when_rates_are_compatible(self):
        table = _table(
            [(Strand.POS, 5, 5)] + [(Strand.POS, 1, 0)] * 600 + [(Strand.POS, 0, 1)] * 400
        )
        fit = fit_junction_strand(table.n_sense, table.depth)
        assert fit.live
        assert fit.n_total == 1010
        assert fit.kappa == pytest.approx(606 / 1012)

    def test_fitted_evidence_count_drives_uncertainty_and_balance(self):
        """Discarded artifact reads do not inflate precision in posterior_variance, wald_interval_95, or
        fit_strand_balance."""
        # 10 genuine (9, 1) junctions (100 reads) + 1,000,000 depth-1 artifact reads
        table_d1 = _table(
            [(Strand.POS, 9, 1)] * 10
            + [(Strand.POS, 1, 0)] * 500_000
            + [(Strand.POS, 0, 1)] * 500_000
        )
        model_d1 = StrandModel.from_sj_table(table_d1)
        balance_d1 = fit_strand_balance(StrandModels(exonic_spliced=model_d1))
        lo_d1, hi_d1 = model_d1.wald_interval_95()
        half_width_d1 = 0.5 * (hi_d1 - lo_d1)

        assert model_d1.n_observations == 1_000_100
        assert model_d1.genuine_n_observations == pytest.approx(100.0, rel=1e-3)
        assert balance_d1.n_observations == 100
        assert balance_d1.live is True
        assert model_d1.posterior_variance() == pytest.approx(0.9 * 0.1 / 100.0, rel=1e-2)
        assert half_width_d1 == pytest.approx(1.96 * np.sqrt(0.09 / 100.0), rel=0.02)

        # 10 genuine (90, 10) junctions (1,000 reads) + 1,000,000 depth-2 (1, 1) artifact reads
        table_d2 = _table([(Strand.POS, 90, 10)] * 10 + [(Strand.POS, 1, 1)] * 500_000)
        model_d2 = StrandModel.from_sj_table(table_d2)
        balance_d2 = fit_strand_balance(StrandModels(exonic_spliced=model_d2))
        lo_d2, hi_d2 = model_d2.wald_interval_95()
        half_width_d2 = 0.5 * (hi_d2 - lo_d2)

        assert model_d2.n_observations == 1_001_000
        assert 950.0 <= model_d2.genuine_n_observations <= 1_100.0
        assert 950 <= balance_d2.n_observations <= 1_100
        assert balance_d2.live is True
        assert model_d2.posterior_variance() > 5e-5
        assert half_width_d2 > 0.015

        # 2×(1, 0) alone carries n_observations == 2
        table_tiny = _table([(Strand.POS, 1, 0)] * 2)
        model_tiny = StrandModel.from_sj_table(table_tiny)
        balance_tiny = fit_strand_balance(StrandModels(exonic_spliced=model_tiny))
        assert model_tiny.genuine_n_observations == pytest.approx(2.0)
        assert balance_tiny.n_observations == 2
        assert balance_tiny.live is True
        assert balance_tiny.rna_sense_frac == pytest.approx(0.75)

    @pytest.mark.parametrize("all_sense", [True, False])
    def test_second_depth_two_junction_keeps_agreeing_singleton_evidence(self, all_sense):
        """Adding an agreeing read that pushes a second junction to depth 2 must not drop the remaining 999
        agreeing singletons (monotone n_observations and specificity across [1]*1001 -> [2,2,2]+[1]*998)."""

        def make_table(depths):
            rows = [(Strand.POS, d, 0) if all_sense else (Strand.POS, 0, d) for d in depths]
            return _table(rows)

        before_bal = fit_strand_balance(
            StrandModels(exonic_spliced=StrandModel.from_sj_table(make_table([2] + [1] * 1_000)))
        )
        after_bal = fit_strand_balance(
            StrandModels(exonic_spliced=StrandModel.from_sj_table(make_table([2, 2] + [1] * 999)))
        )
        assert before_bal.live is True
        assert after_bal.live is True
        assert before_bal.n_observations == 1_002
        assert after_bal.n_observations == 1_003
        assert after_bal.n_observations >= before_bal.n_observations
        assert abs(after_bal.channel_kappa - 0.5) >= abs(before_bal.channel_kappa - 0.5)

        # Full smooth progression: [1]*1001 -> [2]+[1]*1000 -> [2,2]+[1]*999 -> [2,2,2]+[1]*998
        progression = [
            ([1] * 1_001, 1_001),
            ([2] + [1] * 1_000, 1_002),
            ([2, 2] + [1] * 999, 1_003),
            ([2, 2, 2] + [1] * 998, 1_004),
        ]
        prev_spec = 0.0
        for depths, expected_n in progression:
            bal = fit_strand_balance(
                StrandModels(exonic_spliced=StrandModel.from_sj_table(make_table(depths)))
            )
            assert bal.live is True
            assert bal.n_observations == expected_n
            spec = abs(bal.channel_kappa - 0.5)
            assert spec >= prev_spec
            prev_spec = spec

        # Single agreeing singleton added to two depth-2 junctions: [2, 2] + [1] -> 5 obs
        tiny_bal = fit_strand_balance(
            StrandModels(exonic_spliced=StrandModel.from_sj_table(make_table([2, 2, 1])))
        )
        assert tiny_bal.live is True
        assert tiny_bal.n_observations == 5

    def test_noisy_90pct_singleton_transition_stays_smooth_at_second_depth_two_junction(self):
        """90%-stranded [2] + 900×(1,0) + 100×(0,1) vs [2, 2] + 899×(1,0) + 100×(0,1) both credit singletons."""
        before = _table(
            [(Strand.POS, 2, 0)] + [(Strand.POS, 1, 0)] * 900 + [(Strand.POS, 0, 1)] * 100
        )
        after = _table(
            [(Strand.POS, 2, 0)] * 2 + [(Strand.POS, 1, 0)] * 899 + [(Strand.POS, 0, 1)] * 100
        )
        bal_before = fit_strand_balance(
            StrandModels(exonic_spliced=StrandModel.from_sj_table(before))
        )
        bal_after = fit_strand_balance(
            StrandModels(exonic_spliced=StrandModel.from_sj_table(after))
        )
        assert bal_before.live is True
        assert bal_after.live is True
        assert bal_before.n_observations == 1_002
        assert bal_after.n_observations == 1_003
        assert bal_before.rna_sense_frac == pytest.approx(0.90, abs=0.005)
        assert bal_after.rna_sense_frac == pytest.approx(0.90, abs=0.005)

    @pytest.mark.parametrize("sense_protocol", [True, False])
    def test_moderately_stranded_60pct_and_70pct_singleton_transitions_stay_smooth(
        self, sense_protocol
    ):
        """60%-sense [2]+600/400 -> [2,2]+599/400 and 70%-sense [3,3]+699/300 stay smooth without dropping
        singletons or jumping to the small-sample n>=2 rate."""

        def oriented(maj, minor):
            return (Strand.POS, maj, minor) if sense_protocol else (Strand.POS, minor, maj)

        before_60 = _table([oriented(2, 0)] + [oriented(1, 0)] * 600 + [oriented(0, 1)] * 400)
        after_60 = _table([oriented(2, 0)] * 2 + [oriented(1, 0)] * 599 + [oriented(0, 1)] * 400)
        bal_before = fit_strand_balance(
            StrandModels(exonic_spliced=StrandModel.from_sj_table(before_60))
        )
        bal_after = fit_strand_balance(
            StrandModels(exonic_spliced=StrandModel.from_sj_table(after_60))
        )
        expect_60 = 0.601 if sense_protocol else 0.399
        assert bal_before.live is True
        assert bal_after.live is True
        assert bal_before.n_observations == 1_002
        assert bal_after.n_observations == 1_003
        assert bal_before.rna_sense_frac == pytest.approx(expect_60, abs=0.005)
        assert bal_after.rna_sense_frac == pytest.approx(expect_60, abs=0.005)

        table_70 = _table([oriented(3, 0)] * 2 + [oriented(1, 0)] * 699 + [oriented(0, 1)] * 300)
        bal_70 = fit_strand_balance(
            StrandModels(exonic_spliced=StrandModel.from_sj_table(table_70))
        )
        expect_70 = 0.700 if sense_protocol else 0.300
        assert bal_70.live is True
        assert bal_70.n_observations == 1_005
        assert bal_70.rna_sense_frac == pytest.approx(expect_70, abs=0.005)

    @pytest.mark.parametrize("d1_agree,d1_oppose", [(501_000, 499_000), (501_500, 498_500)])
    def test_unstranded_noise_singletons_beside_tiny_n2_neither_dilute_nor_kill(
        self, d1_agree, d1_oppose
    ):
        """2-sigma and 3-sigma fluctuations on 1M unstranded depth-1 singletons beside [2, 2] stay excluded."""
        table = _table(
            [(Strand.POS, 2, 0)] * 2
            + [(Strand.POS, 1, 0)] * d1_agree
            + [(Strand.POS, 0, 1)] * d1_oppose
        )
        bal = fit_strand_balance(StrandModels(exonic_spliced=StrandModel.from_sj_table(table)))
        assert bal.live is True
        assert bal.n_observations == 4
        assert bal.rna_sense_frac == pytest.approx(5 / 6, abs=1e-6)

    @pytest.mark.parametrize("n_doublets", [0, 1, 2])
    @pytest.mark.parametrize("sense_protocol", [True, False])
    def test_strong_depth_one_orientation_beats_few_opposing_doublets(
        self, n_doublets, sense_protocol
    ):
        """1,000 stranded singletons beat 0, 1, or 2 opposing depth-2 junctions in both protocol directions."""
        d1_row = (Strand.POS, 1, 0) if sense_protocol else (Strand.POS, 0, 1)
        opp_doublet = (Strand.POS, 0, 2) if sense_protocol else (Strand.POS, 2, 0)
        table = _table([opp_doublet] * n_doublets + [d1_row] * 1_000)
        fit = fit_junction_strand(table.n_sense, table.depth)
        bal = fit_strand_balance(StrandModels(exonic_spliced=StrandModel.from_sj_table(table)))

        expect = 1_001 / 1_002 if sense_protocol else 1 / 1_002
        assert fit.live is True
        assert fit.kappa == pytest.approx(expect, abs=1e-5)
        assert fit.by_junction is not None
        assert fit.by_junction[0] > fit.by_junction[2]
        assert bal.live is True
        assert bal.n_observations == 1_000
        assert bal.channel_kappa == pytest.approx(expect, abs=1e-5)

    @pytest.mark.parametrize("sense_protocol", [True, False])
    def test_diluted_singletons_excluded_uniformly_at_m_n2_one_and_two(self, sense_protocol):
        """[(100,0)] + 600/400 and [(100,0), (2,0)] + 599/400 both exclude diluted singletons uniformly."""

        def oriented(maj, minor):
            return (Strand.POS, maj, minor) if sense_protocol else (Strand.POS, minor, maj)

        one_n2 = _table([oriented(100, 0)] + [oriented(1, 0)] * 600 + [oriented(0, 1)] * 400)
        two_n2 = _table(
            [oriented(100, 0), oriented(2, 0)] + [oriented(1, 0)] * 599 + [oriented(0, 1)] * 400
        )
        bal_one = fit_strand_balance(StrandModels(exonic_spliced=StrandModel.from_sj_table(one_n2)))
        bal_two = fit_strand_balance(StrandModels(exonic_spliced=StrandModel.from_sj_table(two_n2)))
        expect_one = 101 / 102 if sense_protocol else 1 / 102
        expect_two = 103 / 104 if sense_protocol else 1 / 104

        assert bal_one.live is True
        assert bal_two.live is True
        assert bal_one.n_observations == 100
        assert bal_two.n_observations == 102
        assert bal_one.rna_sense_frac == pytest.approx(expect_one, abs=1e-5)
        assert bal_two.rna_sense_frac == pytest.approx(expect_two, abs=1e-5)

    def test_cross_stratum_tie_stays_dead(self):
        """100×(9,1) vs 100×(0,1) is an exact cross-stratum orientation tie and must stay dead."""
        table = _table([(Strand.POS, 9, 1)] * 100 + [(Strand.POS, 0, 1)] * 100)
        fit = fit_junction_strand(table.n_sense, table.depth)
        bal = fit_strand_balance(StrandModels(exonic_spliced=StrandModel.from_sj_table(table)))

        assert fit.live is False
        assert fit.kappa == 0.5
        assert bal.live is False

    def test_one_sigma_opposing_artifact_noise_does_not_kill_confirmed_n2(self):
        """1-sigma opposing fluctuation across 1M depth-1 artifacts beside 10×(9,1) stays live at 100 obs."""
        table = _table(
            [(Strand.POS, 9, 1)] * 10
            + [(Strand.POS, 1, 0)] * 499_500
            + [(Strand.POS, 0, 1)] * 500_500
        )
        bal = fit_strand_balance(StrandModels(exonic_spliced=StrandModel.from_sj_table(table)))

        assert bal.live is True
        assert bal.n_observations == 100
        assert bal.rna_sense_frac == pytest.approx(91 / 102, abs=1e-4)

    @pytest.mark.parametrize("sense_n2", [False, True])
    def test_fewer_opposing_singletons_cannot_invert_majority_n2_junctions(self, sense_n2):
        """100×(4,6) + 40×(1,0) (and mirror) must never invert to the minority singleton direction or
        violate by_junction[0] >= by_junction[2]."""
        n2_row = (Strand.POS, 6, 4) if sense_n2 else (Strand.POS, 4, 6)
        opp_d1 = (Strand.POS, 0, 1) if sense_n2 else (Strand.POS, 1, 0)
        table = _table([n2_row] * 100 + [opp_d1] * 40)
        fit = fit_junction_strand(table.n_sense, table.depth)
        bal = fit_strand_balance(StrandModels(exonic_spliced=StrandModel.from_sj_table(table)))

        assert fit.live is False
        assert fit.kappa == 0.5
        assert bal.live is False

    @pytest.mark.parametrize("sense_protocol", [True, False])
    @pytest.mark.parametrize("k", [0, 1, 2, 3, 5, 11])
    def test_adding_agreeing_reads_to_doublets_stays_monotonically_live(self, sense_protocol, k):
        """[(0,2)]*2 + [(2,0)]*k + [(1,0)]*(1000-k) (and mirror) must never drop LIVE -> DEAD -> LIVE."""

        def oriented(maj, minor):
            return (Strand.POS, maj, minor) if sense_protocol else (Strand.POS, minor, maj)

        table = _table([oriented(0, 2)] * 2 + [oriented(2, 0)] * k + [oriented(1, 0)] * (1_000 - k))
        fit = fit_junction_strand(table.n_sense, table.depth)
        bal = fit_strand_balance(StrandModels(exonic_spliced=StrandModel.from_sj_table(table)))

        assert fit.live is True
        assert fit.by_junction is not None
        assert fit.by_junction[0] > fit.by_junction[2]
        assert bal.live is True
        if sense_protocol:
            assert bal.channel_kappa == pytest.approx(0.999, abs=0.005)
        else:
            assert bal.channel_kappa == pytest.approx(0.001, abs=0.005)

    @pytest.mark.parametrize(
        "rows",
        [
            [(Strand.POS, 9, 1)] * 100 + [(Strand.POS, 1, 9)] * 100 + [(Strand.POS, 1, 0)] * 1_000,
            [(Strand.POS, 9, 1)] * 100 + [(Strand.POS, 1, 9)] * 100 + [(Strand.POS, 0, 1)] * 1_000,
            [(Strand.POS, 100, 0)] * 2 + [(Strand.POS, 0, 100)] + [(Strand.POS, 1, 0)] * 10,
        ],
    )
    def test_polarized_n2_ties_and_conflicts_stay_dead_beside_singletons(self, rows):
        table = _table(rows)
        fit = fit_junction_strand(table.n_sense, table.depth)
        bal = fit_strand_balance(StrandModels(exonic_spliced=StrandModel.from_sj_table(table)))

        assert fit.live is False
        assert fit.kappa == 0.5
        assert bal.live is False

    def test_noisy_balanced_and_diluted_singletons_remain_excluded_from_n2_fit(self):
        """Noisy-balanced or partially artifact-diluted depth-1 singletons must not pollute a confirmed n>=2 fit."""
        # Noisy-balanced 501k/(499k) beside 10×(9,1): stays unpolluted at 100 obs, wide CI
        noisy_bal_table = _table(
            [(Strand.POS, 9, 1)] * 10
            + [(Strand.POS, 1, 0)] * 501_000
            + [(Strand.POS, 0, 1)] * 499_000
        )
        noisy_model = StrandModel.from_sj_table(noisy_bal_table)
        noisy_bal = fit_strand_balance(StrandModels(exonic_spliced=noisy_model))
        lo, hi = noisy_model.wald_interval_95()
        assert noisy_bal.live is True
        assert noisy_bal.n_observations == 100
        assert noisy_bal.rna_sense_frac == pytest.approx(91 / 102, abs=1e-4)
        assert 0.5 * (hi - lo) == pytest.approx(1.96 * np.sqrt(0.09 / 100.0), rel=0.02)

        # Partially diluted singletons: 1000×(99,1) + 10k×(1,0) + 8k×(0,1) AND + 16k×(1,0) + 2k×(0,1)
        for d1_agree, d1_oppose in [(10_000, 8_000), (16_000, 2_000)]:
            diluted = _table(
                [(Strand.POS, 99, 1)] * 1_000
                + [(Strand.POS, 1, 0)] * d1_agree
                + [(Strand.POS, 0, 1)] * d1_oppose
            )
            dil_model = StrandModel.from_sj_table(diluted)
            dil_bal = fit_strand_balance(StrandModels(exonic_spliced=dil_model))
            assert dil_bal.live is True
            assert dil_bal.n_observations == pytest.approx(100_000, rel=1e-3)
            assert dil_bal.rna_sense_frac == pytest.approx(0.99, abs=1e-3)

    @pytest.mark.parametrize(
        "s,n",
        [
            (
                np.array([9] * 10_000 + [20_000], dtype=np.int64),
                np.array([10] * 10_000 + [200_000], dtype=np.int64),
            ),
            (
                np.array([1] * 295 + [0] * 205, dtype=np.int64),
                np.array([1] * 500, dtype=np.int64),
            ),
            (
                np.array([1] * 295 + [0] * 205 + [2], dtype=np.int64),
                np.array([1] * 500 + [2], dtype=np.int64),
            ),
            (
                np.array([2, 2] + [1] * 999, dtype=np.int64),
                np.array([2, 2] + [1] * 999, dtype=np.int64),
            ),
        ],
    )
    def test_exact_mirror_symmetry_between_protocol_directions(self, s, n):
        fwd = junction_classes(s, n)
        rev = junction_classes(n - s, n)
        assert fwd.kappa == pytest.approx(1.0 - rev.kappa, abs=1e-15)
        assert fwd.by_junction == rev.by_junction
        assert fwd.by_fragment == rev.by_fragment


class TestUnstrandedAndTies:
    """Genuinely unstranded libraries and unresolved orientation ties keep the strand channel dead."""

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
