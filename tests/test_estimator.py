"""The locus EM: `AbundanceEstimator`, the native batch wrapper it drives, and the warm start that seeds it.

The first block runs the estimator over `ScoredFragments` and a mock index: locus assignment, posterior means,
multimappers, the output tables, effective lengths, the gDNA component and whole counts. The second calls
`run_batch_locus_em_partitioned` directly on the production path: structural gDNA eligibility, the aggregate RNA
prior, and its share to every RNA component in proportion to the evidence. The third gates the warm start and the per-transcript RNA prior weight.
"""

from __future__ import annotations

import dataclasses

import numpy as np
import pandas as pd
import pytest

from rigel.types import Strand
from rigel.native import PackedCoverage, PackedLikelihoods
from rigel.splice import (
    SpliceStrandCol,
)
from rigel.config import EMConfig
from rigel.estimator import AbundanceEstimator, TranscriptGeometry
from rigel.scored_fragments import ScoredFragments

from _em_harness import _UNSPLICED_SENSE, em_partition, _make_locus_em_data, packed, _run_and_assign

# =====================================================================
# Helpers — lightweight mock index + fixtures
# =====================================================================


class MockIndex:
    """Minimal mock of TranscriptIndex with the arrays AbundanceEstimator needs."""

    def __init__(
        self,
        num_transcripts,
        num_genes,
        t_to_g,
        t_to_strand,
        g_to_strand,
        t_ids=None,
        g_ids=None,
        g_names=None,
        t_gnames=None,
    ):
        self.num_transcripts = num_transcripts
        self.num_genes = num_genes
        self.t_to_g_arr = np.array(t_to_g, dtype=np.int64)
        self.t_to_strand_arr = np.array(t_to_strand, dtype=np.int64)

        # DataFrames for output methods
        if t_ids is None:
            t_ids = [f"t{i}" for i in range(num_transcripts)]
        if g_ids is None:
            g_ids = [f"g{i}" for i in range(num_genes)]
        if g_names is None:
            g_names = [f"Gene{i}" for i in range(num_genes)]
        if t_gnames is None:
            t_gnames = [g_names[g] for g in t_to_g]

        self.t_df = pd.DataFrame(
            {
                "t_id": t_ids,
                "g_id": [g_ids[g] for g in t_to_g],
                "g_name": t_gnames,
                "g_type": ["protein_coding"] * num_transcripts,
                "ref": ["chr1"] * num_transcripts,
                "strand": t_to_strand,
                "start": list(range(0, num_transcripts * 1000, 1000)),
                "end": list(range(500, num_transcripts * 1000 + 500, 1000)),
                "length": [500] * num_transcripts,
                "is_basic": [True] * num_transcripts,
                "is_mane": [False] * num_transcripts,
                "is_single_exon": [False] * num_transcripts,
                "is_synthetic": [False] * num_transcripts,
                "span_t_index": [-1] * num_transcripts,
                "span_n_contributors": [0] * num_transcripts,
            }
        )
        self.g_df = pd.DataFrame(
            {
                "g_id": g_ids,
                "g_name": g_names,
                "g_type": ["protein_coding"] * num_genes,
                "ref": ["chr1"] * num_genes,
                "strand": g_to_strand,
                "start": list(range(0, num_genes * 2000, 2000)),
                "end": list(range(1500, num_genes * 2000 + 1500, 2000)),
                "is_synthetic": [False] * num_genes,
            }
        )


def _make_index():
    """3 transcripts, 2 genes.

    t0, t1 → g0 (+strand)
    t2     → g1 (-strand)
    """
    return MockIndex(
        num_transcripts=3,
        num_genes=2,
        t_to_g=[0, 0, 1],
        t_to_strand=[int(Strand.POS), int(Strand.POS), int(Strand.NEG)],
        g_to_strand=[int(Strand.POS), int(Strand.NEG)],
    )


def _lengths(values):
    """One effective length per transcript, the same for the output and the EM (capture-off); where it is 0 no fragment
    fits, and the conditional length is undefined."""
    a = np.asarray(values, dtype=np.float64)
    return TranscriptGeometry(
        effective_lengths=a,
        effective_lengths_em=a,
        conditional_effective_lengths=np.where(a > 0.0, a, np.nan),
    )


def _make_em_data(t_indices_per_unit):
    """Build ScoredFragments from a list of per-unit candidate lists, every candidate an unspliced
    sense hit at log-likelihood 0.

    The global ScoredFragments contains RNA candidates only (no gDNA).
    """
    offsets = [0]
    flat_t = []
    for t_list in t_indices_per_unit:
        flat_t.extend(t_list)
        offsets.append(len(flat_t))

    n_units = len(t_indices_per_unit)
    n_candidates = len(flat_t)

    return ScoredFragments(
        offsets=np.array(offsets, dtype=np.int64),
        t_indices=np.array(flat_t, dtype=np.int32),
        log_liks=packed(PackedLikelihoods, np.zeros(n_candidates)),
        count_cols=np.full(n_candidates, _UNSPLICED_SENSE, dtype=np.uint8),
        coverage_weights=packed(PackedCoverage, np.ones(n_candidates)),
        gdna_excluded=np.zeros(n_units, dtype=bool),
        gdna_log_liks=np.full(n_units, -np.inf, dtype=np.float32),
        frag_ids=np.arange(n_units, dtype=np.int64),
        frag_class=np.zeros(n_units, dtype=np.int8),
        n_units=n_units,
        n_candidates=n_candidates,
    )


# =====================================================================
# ScoredFragments construction
# =====================================================================


class TestScoredFragments:
    def test_empty_em_data(self):
        em = _make_em_data([])
        assert em.n_units == 0
        assert em.n_candidates == 0
        assert len(em.offsets) == 1
        assert em.offsets[0] == 0

    def test_single_unit_two_candidates(self):
        em = _make_em_data([[0, 1]])
        assert em.n_units == 1
        assert em.n_candidates == 2
        assert list(em.offsets) == [0, 2]
        assert list(em.t_indices) == [0, 1]

    def test_multiple_units(self):
        em = _make_em_data([[0, 1], [2], [0, 1, 2]])
        assert em.n_units == 3
        assert em.n_candidates == 6
        assert list(em.offsets) == [0, 2, 3, 6]

    def test_the_locus_em_fields_are_populated(self):
        """The locus-EM fields are populated."""
        em = _make_em_data([[0, 1]])
        assert em.gdna_excluded.shape == (1,)
        assert em.gdna_log_liks.shape == (1,)
        assert em.gdna_log_liks[0] == -np.inf  # default unspliced


# =====================================================================
# Locus EM — convergence tests
# =====================================================================


class TestLocusEM:
    def test_empty_locus_em(self):
        """Empty ScoredFragments produces zero em_counts."""
        rc = AbundanceEstimator(3, em_config=EMConfig(seed=42))
        bundle = _make_locus_em_data([], num_transcripts=3)
        _run_and_assign(rc, bundle, em_iterations=5)
        assert rc.em_counts.sum() == 0.0

    def test_uniform_priors_stay_uniform(self):
        """With no unambig counts and equal likelihoods, the transcripts' em_counts stay uniform."""
        rc = AbundanceEstimator(3, em_config=EMConfig(seed=42))
        bundle = _make_locus_em_data([[0, 1]] * 1000, num_transcripts=3)
        _run_and_assign(rc, bundle, em_iterations=10)

        # transcripts 0 and 1 should receive approximately equal counts
        t0_em = rc.em_counts[0].sum()
        t1_em = rc.em_counts[1].sum()
        assert t0_em == pytest.approx(t1_em, rel=0.05)
        # t2 not in any unit → no counts
        assert rc.em_counts[2].sum() < t0_em * 0.01

    def test_unambig_counts_bias_em(self):
        """Unique counts on t0 should bias EM toward t0."""
        rc = AbundanceEstimator(3, em_config=EMConfig(seed=42))
        rc.unambig_counts[0, _UNSPLICED_SENSE] = 100.0

        bundle = _make_locus_em_data(
            [[0, 1]] * 500,
            num_transcripts=3,
            rc=rc,
        )
        _run_and_assign(rc, bundle, em_iterations=10)

        assert rc.em_counts[0].sum() > rc.em_counts[1].sum()

    def test_the_least_budget_uses_unambig_priors(self):
        """The least budget, one EM step, still runs one SQUAREM step, so every unit is assigned, and the unambig
        counts tilt the split toward t0."""
        rc = AbundanceEstimator(3, em_config=EMConfig(seed=42))
        rc.unambig_counts[0, 0] = 10.0
        rc.unambig_counts[1, 0] = 5.0

        bundle = _make_locus_em_data(
            [[0, 1]] * 100,
            num_transcripts=3,
            rc=rc,
        )
        _run_and_assign(rc, bundle, em_iterations=1)

        # t0 gets more prior weight than t1
        assert rc.em_counts[0].sum() > rc.em_counts[1].sum()
        assert rc.em_counts.sum() == pytest.approx(100.0, abs=1.0)

    def test_likelihood_influences_em(self):
        """Candidates with higher likelihoods should attract more mass."""
        rc = AbundanceEstimator(3, em_config=EMConfig(seed=42))
        bundle = _make_locus_em_data(
            [[0, 1]] * 1000,
            log_liks_per_unit=[[0.0, -10.0]] * 1000,
            num_transcripts=3,
        )
        _run_and_assign(rc, bundle, em_iterations=10)

        assert rc.em_counts[0].sum() > rc.em_counts[1].sum()


# =====================================================================
# Locus assignment — the default sampled draw, and fractional where a test sets it
# =====================================================================


class TestLocusAssignment:
    def test_single_candidate_gets_full_count(self):
        """Unit with one candidate → count goes entirely to that transcript."""
        rc = AbundanceEstimator(3, em_config=EMConfig(seed=42))
        bundle = _make_locus_em_data([[0]], num_transcripts=3)
        _run_and_assign(rc, bundle, em_iterations=1)

        assert rc.em_counts[0].sum() == pytest.approx(1.0)
        assert rc.em_counts.sum() == pytest.approx(1.0)

    def test_two_candidates_assigns_one(self):
        """Each unit contributes exactly 1.0 total count."""
        rc = AbundanceEstimator(3, em_config=EMConfig(seed=42))
        bundle = _make_locus_em_data([[0, 1]], num_transcripts=3)
        _run_and_assign(rc, bundle, em_iterations=1)

        assert rc.em_counts.sum() == pytest.approx(1.0)

    def test_n_units_equals_n_counts(self):
        """N ambiguous units → N total em_counts."""
        rc = AbundanceEstimator(3, em_config=EMConfig(seed=42))
        bundle = _make_locus_em_data([[0, 1]] * 100, num_transcripts=3)
        _run_and_assign(rc, bundle, em_iterations=5)

        assert rc.em_counts.sum() == pytest.approx(100.0, abs=1.0)

    def test_total_counts_equals_unambig_plus_em(self):
        """t_counts = unambig_counts + em_counts."""
        rc = AbundanceEstimator(3, em_config=EMConfig(seed=42))

        # 10 unambig, set directly
        rc.unambig_counts[0, _UNSPLICED_SENSE] = 10.0

        # 5 ambiguous
        bundle = _make_locus_em_data([[0, 1]] * 5, num_transcripts=3, rc=rc)
        _run_and_assign(rc, bundle, em_iterations=5)

        assert rc.unambig_counts.sum() == 10.0
        assert rc.em_counts.sum() == pytest.approx(5.0, abs=0.5)
        np.testing.assert_array_almost_equal(
            rc.t_counts, rc.unambig_counts + rc.em_counts, decimal=1
        )

    def test_distribution_follows_priors(self):
        """Over many fragments, sampled assignments follow the unambig priors."""
        rc = AbundanceEstimator(3, em_config=EMConfig(seed=42))
        rc.unambig_counts[0, _UNSPLICED_SENSE] = 90.0
        rc.unambig_counts[1, _UNSPLICED_SENSE] = 10.0

        bundle = _make_locus_em_data(
            [[0, 1]] * 10000,
            num_transcripts=3,
            rc=rc,
        )
        _run_and_assign(rc, bundle, em_iterations=10)

        t0_em = rc.em_counts[0].sum()
        t1_em = rc.em_counts[1].sum()
        assert t0_em > t1_em
        # Both should receive counts (not hard-gated to one)
        assert t1_em > 500  # ~10% of 10000

    def test_writes_to_em_not_unambig(self):
        """Batch EM only writes to em_counts."""
        rc = AbundanceEstimator(3, em_config=EMConfig(seed=42))
        bundle = _make_locus_em_data([[0, 1]] * 50, num_transcripts=3)

        unique_before = rc.unambig_counts.copy()
        _run_and_assign(rc, bundle, em_iterations=5)

        np.testing.assert_array_equal(rc.unambig_counts, unique_before)
        assert rc.em_counts.sum() == pytest.approx(50.0, abs=1.0)

    def test_splice_strand_col_respected(self):
        """Count goes to the correct column (category×strand)."""
        cc = int(SpliceStrandCol.SPLICED_ANNOT_ANTISENSE)
        rc = AbundanceEstimator(3, em_config=EMConfig(seed=42))
        bundle = _make_locus_em_data(
            [[0]],
            count_cols_per_unit=[[cc]],
            num_transcripts=3,
        )
        _run_and_assign(rc, bundle, em_iterations=1)

        assert rc.em_counts[0, cc] == pytest.approx(1.0, abs=0.1)
        assert rc.em_counts.sum() == pytest.approx(1.0, abs=0.1)

    def test_deterministic_with_same_seed(self):
        """The sampled assignment is deterministic for a fixed seed."""
        results = []
        for _ in range(3):
            rc = AbundanceEstimator(3, em_config=EMConfig(seed=42))
            rc.unambig_counts[0, _UNSPLICED_SENSE] = 50.0
            rc.unambig_counts[1, _UNSPLICED_SENSE] = 50.0
            bundle = _make_locus_em_data(
                [[0, 1]] * 100,
                num_transcripts=3,
                rc=rc,
            )
            _run_and_assign(rc, bundle, em_iterations=10)
            results.append(rc.em_counts.copy())

        np.testing.assert_array_equal(results[0], results[1])
        np.testing.assert_array_equal(results[1], results[2])

    def test_different_seeds_same_expected_counts(self):
        """Different seeds do not affect fractional (expected-count) assignment."""
        counts = []
        for seed in [1, 2]:
            rc = AbundanceEstimator(3, em_config=EMConfig(seed=seed, assignment_mode="fractional"))
            rc.unambig_counts[0, _UNSPLICED_SENSE] = 50.0
            rc.unambig_counts[1, _UNSPLICED_SENSE] = 50.0
            bundle = _make_locus_em_data(
                [[0, 1]] * 100,
                num_transcripts=3,
                rc=rc,
            )
            _run_and_assign(rc, bundle, em_iterations=10)
            counts.append(rc.em_counts.copy())

        np.testing.assert_array_equal(counts[0], counts[1])

    def test_fractional_counts(self):
        """EM counts may be fractional under expected-count assignment."""
        rc = AbundanceEstimator(3, em_config=EMConfig(seed=42, assignment_mode="fractional"))
        rc.unambig_counts[0, _UNSPLICED_SENSE] = 50.0
        rc.unambig_counts[1, _UNSPLICED_SENSE] = 30.0

        bundle = _make_locus_em_data(
            [[0, 1]] * 200,
            num_transcripts=3,
            rc=rc,
        )
        _run_and_assign(rc, bundle, em_iterations=10)

        frac = rc.em_counts - np.floor(rc.em_counts)
        assert np.any(frac > 0.0)

    def test_equal_candidates_share_counts(self):
        """Equal-probability candidates all receive counts.

        With 4 candidates of equal probability (~25%), all should
        receive a substantial share over many fragments.
        """
        rc = AbundanceEstimator(4, em_config=EMConfig(seed=42))
        bundle = _make_locus_em_data(
            [[0, 1, 2, 3]] * 10000,
            num_transcripts=4,
        )
        _run_and_assign(rc, bundle, em_iterations=10)

        per_t = rc.em_counts.sum(axis=1)
        # Each should get ~2500 counts; verify all get at least 2000
        for t in range(4):
            assert per_t[t] > 2000, f"t{t} got {per_t[t]} counts — expected ~2500"
        assert rc.em_counts.sum() == pytest.approx(10000.0, abs=10.0)


# =====================================================================
# Posterior mean
# =====================================================================


class TestPosteriorMean:
    def test_no_em_returns_nan(self):
        rc = AbundanceEstimator(3, em_config=EMConfig(seed=42))
        pm = rc.posterior_mean()
        assert np.all(np.isnan(pm))

    def test_single_candidate_posterior_one(self):
        """One candidate per unit → posterior is 1.0, mean is 1.0."""
        rc = AbundanceEstimator(3, em_config=EMConfig(seed=42))
        bundle = _make_locus_em_data([[0]] * 10, num_transcripts=3)
        _run_and_assign(rc, bundle, em_iterations=1)

        pm = rc.posterior_mean()
        assert pm[0] == pytest.approx(1.0)
        assert np.isnan(pm[1])  # no assignments
        assert np.isnan(pm[2])

    def test_strong_prior_high_posterior(self):
        """Strong prior → assigned units have high mean posterior."""
        rc = AbundanceEstimator(2, em_config=EMConfig(seed=42))
        rc.unambig_counts[0, _UNSPLICED_SENSE] = 100.0
        bundle = _make_locus_em_data(
            [[0, 1]] * 100,
            num_transcripts=2,
            rc=rc,
        )
        _run_and_assign(rc, bundle, em_iterations=10)

        pm = rc.posterior_mean()
        # t0 gets most assignments with high posterior
        assert pm[0] > 0.8


# =====================================================================
# Simultaneous resolution — no phase ordering bias
# =====================================================================


class TestSimultaneousResolution:
    """Verify that isoform-ambig and gene-ambig fragments
    are resolved simultaneously, not sequentially."""

    def test_same_counts_regardless_of_order(self):
        """Shuffling ambiguous units produces identical EM counts.

        EM convergence is order-independent.  Expected counts agree.
        """
        rc1 = AbundanceEstimator(4, em_config=EMConfig(seed=42, assignment_mode="fractional"))
        rc1.unambig_counts[0, 0] = 50.0
        rc1.unambig_counts[2, 0] = 30.0

        units = [[0, 1]] * 200 + [[0, 2]] * 200
        bundle1 = _make_locus_em_data(units, num_transcripts=4, rc=rc1)
        _run_and_assign(rc1, bundle1, em_iterations=10)

        rc2 = AbundanceEstimator(4, em_config=EMConfig(seed=42, assignment_mode="fractional"))
        rc2.unambig_counts[0, 0] = 50.0
        rc2.unambig_counts[2, 0] = 30.0

        units_rev = [[0, 2]] * 200 + [[0, 1]] * 200
        bundle2 = _make_locus_em_data(units_rev, num_transcripts=4, rc=rc2)
        _run_and_assign(rc2, bundle2, em_iterations=10)

        np.testing.assert_allclose(rc1.em_counts, rc2.em_counts, atol=1e-10)
        # Total counts should match (400 units each)
        assert rc1.em_counts.sum() == pytest.approx(400.0, abs=1.0)
        assert rc2.em_counts.sum() == pytest.approx(400.0, abs=1.0)


# =====================================================================
# Multimapper-like units (multi-alignment molecules)
# =====================================================================


class TestMultimapperEM:
    def test_multimapper_molecule_one_count(self):
        """Multimapper molecule (many candidates) → exactly 1.0 total count."""
        rc = AbundanceEstimator(4, em_config=EMConfig(seed=42))
        bundle = _make_locus_em_data([[0, 1, 2, 3]], num_transcripts=4)
        _run_and_assign(rc, bundle, em_iterations=5)

        assert rc.em_counts.sum() == pytest.approx(1.0, abs=0.1)

    def test_multimapper_and_ambig_together(self):
        """Mixed ambiguous + multimapper units in same EM."""
        rc = AbundanceEstimator(4, em_config=EMConfig(seed=42))
        rc.unambig_counts[0, 0] = 100.0

        units = [[0, 1]] * 50 + [[0, 2]] * 50 + [[0, 1, 2, 3]] * 25
        bundle = _make_locus_em_data(units, num_transcripts=4, rc=rc)
        _run_and_assign(rc, bundle, em_iterations=10)

        assert rc.em_counts.sum() == pytest.approx(125.0, abs=2.0)


# =====================================================================
# Primary counts DataFrame output
# =====================================================================


class TestCountsOutput:
    def test_get_counts_df_columns(self):
        index = _make_index()
        rc = AbundanceEstimator(3, em_config=EMConfig(seed=42))
        df = rc.get_counts_df(index)
        assert df.shape[0] == 3
        expected_cols = [
            "transcript_id",
            "gene_id",
            "gene_name",
            "gene_type",
            "ref",
            "strand",
            "start",
            "end",
            "length",
            "effective_length",
            "em_effective_length",
            "locus_id",
            "nascent_id",
            "is_basic",
            "is_mane",
            "is_single_exon",
            "count",
            "count_unambig",
            "count_em",
            "count_spliced",
            "count_own",
            "count_nascent",
            "tpm",
            "tpm_cond",
            "tpm_total_rna",
            "posterior_mean",
        ]
        assert list(df.columns) == expected_cols

    def test_counts_df_keeps_raw_and_em_effective_lengths_separate(self):
        index = _make_index()
        geometry = TranscriptGeometry(
            effective_lengths=np.array([100.0, 200.0, 300.0]),
            effective_lengths_em=np.array([50.0, 100.0, 300.0]),
            conditional_effective_lengths=np.array([100.0, 200.0, 300.0]),
        )
        rc = AbundanceEstimator(3, em_config=EMConfig(seed=42), geometry=geometry)

        df = rc.get_counts_df(index)
        assert df.loc[0, "effective_length"] == pytest.approx(100.0)
        assert df.loc[0, "em_effective_length"] == pytest.approx(50.0)

    @pytest.mark.parametrize(
        "lengths, lengths_em",
        [
            ([100.0, np.nan, 300.0], [100.0, 100.0, 300.0]),
            ([100.0, np.inf, 300.0], [100.0, 100.0, 300.0]),
            ([100.0, 200.0], [100.0, 100.0, 300.0]),
            ([100.0, 200.0, 300.0], [100.0, 100.0]),
        ],
    )
    def test_effective_lengths_that_are_not_one_finite_length_per_transcript_are_refused(
        self, lengths, lengths_em
    ):
        """A NaN output length survived the floor (``max(nan, 1)`` is NaN) and a short array was read as it was."""
        geometry = TranscriptGeometry(
            effective_lengths=np.array(lengths),
            effective_lengths_em=np.array(lengths_em),
            conditional_effective_lengths=np.ones(3),
        )
        with pytest.raises(ValueError, match="one finite"):
            AbundanceEstimator(3, em_config=EMConfig(seed=42), geometry=geometry)

    def test_get_gene_counts_df_columns(self):
        index = _make_index()
        rc = AbundanceEstimator(3, em_config=EMConfig(seed=42))
        df = rc.get_gene_counts_df(index)
        assert df.shape[0] == 2
        expected_cols = [
            "gene_id",
            "gene_name",
            "gene_type",
            "ref",
            "strand",
            "start",
            "end",
            "n_transcripts",
            "locus_id",
            "effective_length",
            "count",
            "count_unambig",
            "count_em",
            "count_spliced",
            "count_own",
            "shares_with",
            "shares_count",
            "tpm",
            "tpm_cond",
        ]
        assert list(df.columns) == expected_cols

    def test_counts_include_both_sources(self):
        """Total count sums unambig + em counts."""
        index = _make_index()
        rc = AbundanceEstimator(3, em_config=EMConfig(seed=42))
        rc.unambig_counts[0, _UNSPLICED_SENSE] = 5.0
        rc.em_counts[0, _UNSPLICED_SENSE] = 3.0

        df = rc.get_counts_df(index)
        assert df.loc[0, "count"] == 8.0
        assert df.loc[0, "count_unambig"] == 5.0
        assert df.loc[0, "count_em"] == 3.0

    def test_gene_counts_aggregate(self):
        """Gene counts aggregate across transcripts."""
        index = _make_index()
        rc = AbundanceEstimator(3, em_config=EMConfig(seed=42))
        rc.unambig_counts[0, _UNSPLICED_SENSE] = 5.0
        rc.unambig_counts[1, _UNSPLICED_SENSE] = 3.0  # same gene
        rc.unambig_counts[2, _UNSPLICED_SENSE] = 7.0  # different gene

        df = rc.get_gene_counts_df(index)
        assert df.loc[0, "count"] == 8.0  # g0 = t0 + t1
        assert df.loc[1, "count"] == 7.0  # g1 = t2

    def test_a_genes_tpm_is_the_sum_of_its_transcripts_tpms(self):
        """Isoforms of unequal length: the gene table's TPM is the transcript table's summed by gene, and both sum to a
        million. A count-weighted arithmetic mean length read gene A at 645,161 against its isoforms' 846,154."""
        index = _make_index()  # t0,t1 -> g0; t2 -> g1
        rc = AbundanceEstimator(
            3, em_config=EMConfig(seed=42), geometry=_lengths([100.0, 1000.0, 500.0])
        )
        rc.unambig_counts[:, _UNSPLICED_SENSE] = 100.0
        tx = rc.get_counts_df(index)
        genes = rc.get_gene_counts_df(index).set_index("gene_id")
        summed = tx.groupby("gene_id", observed=True)["tpm"].sum()
        for g in genes.index:
            assert genes.loc[g, "tpm"] == pytest.approx(summed[g], rel=1e-12)
        assert genes["tpm"].sum() == pytest.approx(1e6)
        assert genes.loc[genes.index[0], "tpm"] == pytest.approx(
            1e6 * (0.01 + 0.001) / (0.01 + 0.001 + 0.002)
        )

    def test_gene_effective_length_abundance_weighted(self):
        """A gene's effective length weights its transcripts' lengths by abundance (c/L): Σc / Σ(c/L)."""
        index = _make_index()  # t0,t1 → g0; t2 → g1
        rc = AbundanceEstimator(
            3, em_config=EMConfig(seed=42), geometry=_lengths([500.0, 1000.0, 300.0])
        )
        # t0 gets 90% of counts, t1 gets 10% → weighted toward t0
        rc.unambig_counts[0, _UNSPLICED_SENSE] = 90.0
        rc.unambig_counts[1, _UNSPLICED_SENSE] = 10.0
        # t2 has counts too
        rc.unambig_counts[2, _UNSPLICED_SENSE] = 50.0

        df = rc.get_gene_counts_df(index)
        # g0: (90 + 10) / (90/500 + 10/1000) = 100 / 0.19
        assert df.loc[0, "effective_length"] == pytest.approx(100.0 / 0.19)
        # g1: single transcript → 300
        assert df.loc[1, "effective_length"] == pytest.approx(300.0)

    def test_gene_effective_length_zero_counts_uses_mean(self):
        """Zero-count genes use unweighted mean of transcript effective lengths."""
        index = _make_index()  # t0,t1 → g0; t2 → g1
        rc = AbundanceEstimator(
            3, em_config=EMConfig(seed=42), geometry=_lengths([500.0, 1000.0, 300.0])
        )
        # No counts at all → both genes are zero-count

        df = rc.get_gene_counts_df(index)
        # g0: mean(500, 1000) = 750
        assert df.loc[0, "effective_length"] == pytest.approx(750.0)
        # g1: mean(300) = 300
        assert df.loc[1, "effective_length"] == pytest.approx(300.0)

    def test_spliced_counts(self):
        """count_spliced sums the spliced type's two strand columns, and nothing else."""
        index = _make_index()
        rc = AbundanceEstimator(3, em_config=EMConfig(seed=42))
        rc.unambig_counts[0, SpliceStrandCol.SPLICED_ANNOT_SENSE] = 3.0
        rc.unambig_counts[0, SpliceStrandCol.SPLICED_ANNOT_ANTISENSE] = 2.0
        # UNSPLICED (should not be in count_spliced)
        rc.unambig_counts[0, _UNSPLICED_SENSE] = 10.0

        df = rc.get_counts_df(index)
        assert df.loc[0, "count_spliced"] == 5.0
        assert df.loc[0, "count"] == 15.0

    def test_identifiers_present(self):
        """Output includes transcript/gene identifiers."""
        index = _make_index()
        rc = AbundanceEstimator(3, em_config=EMConfig(seed=42))
        df = rc.get_counts_df(index)
        assert list(df["transcript_id"]) == ["t0", "t1", "t2"]
        assert list(df["gene_id"]) == ["g0", "g0", "g1"]

    def test_a_span_an_annotated_single_exon_transcript_covers_is_no_nascent_span(self):
        """``nascent_id`` and ``count_nascent`` name a transcript's synthetic span, and the nascent table's rows
        are the synthetic spans alone. Where an annotated single-exon transcript covers a multi-exon transcript's
        merged span, the index makes it the span's entity and adds no synthetic span; it is annotated RNA, a row
        of the transcript table, so the transcript whose span it covers has no nascent span ("." and 0) and the
        coverer is no row of the nascent table."""
        # t0, t4: multi-exon, their span the synthetic t5; t1: multi-exon, its span covered by t2;
        # t2: single-exon, the coverer, naming itself; t3: single-exon, covering nothing; t5: synthetic
        index = MockIndex(
            num_transcripts=6,
            num_genes=6,
            t_to_g=[0, 1, 2, 3, 4, 5],
            t_to_strand=[int(Strand.POS)] * 6,
            g_to_strand=[int(Strand.POS)] * 6,
        )
        index.t_df["is_single_exon"] = [False, False, True, True, False, True]
        index.t_df["is_synthetic"] = [False, False, False, False, False, True]
        index.t_df["span_t_index"] = [5, 2, 2, -1, 5, -1]
        index.t_df["span_n_contributors"] = [0, 0, 1, 0, 0, 2]
        rc = AbundanceEstimator(6, em_config=EMConfig(seed=42))
        rc.unambig_counts[:, _UNSPLICED_SENSE] = [10.0, 20.0, 7.0, 3.0, 5.0, 4.0]

        quant = rc.get_counts_df(index)
        assert quant["transcript_id"].tolist() == ["t0", "t1", "t2", "t3", "t4"]
        assert quant["nascent_id"].tolist() == ["t5", ".", ".", ".", "t5"]
        assert quant["count_nascent"].tolist() == [4.0, 0.0, 0.0, 0.0, 4.0]
        assert quant["is_single_exon"].tolist() == [False, False, True, True, False]

        nascent = rc.get_nascent_quant_df(index)
        assert nascent["nascent_id"].tolist() == ["t5"]
        row = nascent.iloc[0]
        assert (row["count"], row["n_annotated"], row["count_annotated"]) == (4.0, 2, 15.0)

        # a synthetic span no transcript names is an inconsistent index: refused, not dropped from the table
        index.t_df["span_t_index"] = [-1, 2, 2, -1, -1, -1]
        with pytest.raises(ValueError, match="synthetic span"):
            rc.get_nascent_quant_df(index)

        # a strand code that is no Strand is refused, not clipped to a glyph
        index.t_df["strand"] = [int(Strand.POS)] * 5 + [7]
        with pytest.raises(ValueError, match="strand code"):
            rc.get_counts_df(index)


class TestPartitionedEffectiveLength:
    """Production partitioned EM must consume per-transcript L̃ values."""

    def test_partitioned_em_uses_nontrivial_effective_lengths(self):
        units = [[0, 1]] * 100

        rc_equal = AbundanceEstimator(
            2,
            em_config=EMConfig(seed=42, assignment_mode="fractional"),
        )
        _run_and_assign(
            rc_equal,
            _make_locus_em_data(units, num_transcripts=2),
            em_iterations=100,
        )
        equal_counts = rc_equal.em_counts.sum(axis=1)
        np.testing.assert_allclose(equal_counts[0], equal_counts[1], rtol=1e-3, atol=1e-3)

        rc_len = AbundanceEstimator(
            2,
            em_config=EMConfig(seed=42, assignment_mode="fractional"),
            geometry=_lengths([10.0, 1.0]),
        )
        _run_and_assign(
            rc_len,
            _make_locus_em_data(units, num_transcripts=2),
            em_iterations=100,
        )
        length_counts = rc_len.em_counts.sum(axis=1)

        assert length_counts[1] > length_counts[0] * 5.0


# =====================================================================
# gDNA in locus EM — unspliced fragments compete with the gDNA component
# =====================================================================


class TestGDNAInLocusEM:
    """Verify the gDNA component competes with RNA in locus EM."""

    def test_gdna_absorbs_when_init_high(self):
        """With a gDNA prior count of 5 and equal likelihoods, gDNA takes a share."""
        rc = AbundanceEstimator(2, em_config=EMConfig(seed=42, assignment_mode="fractional"))
        bundle = _make_locus_em_data(
            [[0]] * 100,
            num_transcripts=2,
            include_gdna=True,
            gdna_prior_count=5.0,
            gdna_log_lik=0.0,
        )
        pool_counts = _run_and_assign(rc, bundle, em_iterations=10)
        gdna_count = pool_counts["gdna"]

        # gDNA should absorb some fragments
        assert gdna_count > 0

    def test_strong_rna_beats_gdna(self):
        """When transcript likelihood >> gDNA, most go to transcript."""
        rc = AbundanceEstimator(2, em_config=EMConfig(seed=42))
        rc.unambig_counts[0, _UNSPLICED_SENSE] = 500.0
        bundle = _make_locus_em_data(
            [[0]] * 100,
            log_liks_per_unit=[[0.0]] * 100,
            num_transcripts=2,
            rc=rc,
            include_gdna=True,
            gdna_prior_count=1.0,
            gdna_log_lik=-20.0,
        )
        pool_counts = _run_and_assign(rc, bundle, em_iterations=10)
        gdna_count = pool_counts["gdna"]

        assert rc.em_counts[0].sum() > 90
        assert gdna_count < 10

    def test_total_counts_preserved_with_gdna(self):
        """em_counts + gdna == n_units."""
        rc = AbundanceEstimator(2, em_config=EMConfig(seed=42))
        bundle = _make_locus_em_data(
            [[0, 1]] * 200,
            num_transcripts=2,
            include_nascent=True,
            include_gdna=True,
            gdna_prior_count=3.0,
        )
        pool_counts = _run_and_assign(rc, bundle, em_iterations=10)
        gdna_count = pool_counts["gdna"]

        total = rc.em_counts.sum() + gdna_count
        assert total == pytest.approx(200.0, abs=1.0)

    def test_no_gdna_candidate_means_no_gdna_assignment(self):
        """Without gDNA candidate, all counts go to RNA."""
        rc = AbundanceEstimator(2, em_config=EMConfig(seed=42))
        bundle = _make_locus_em_data(
            [[0, 1]] * 100,
            num_transcripts=2,
            include_gdna=False,
        )
        pool_counts = _run_and_assign(rc, bundle, em_iterations=5)
        gdna_count = pool_counts["gdna"]

        assert gdna_count == 0.0
        assert rc.em_counts.sum() == pytest.approx(100.0, abs=1.0)


# =====================================================================
# Whole counts: count first, then draw to the counts
# =====================================================================


def _one_locus(units, *, mode, seed=0, unambig=(), n_t=3, include_gdna=False, log_liks=None):
    """One locus through the native EM. Returns each transcript's EM count, the gDNA count, the locus's
    stats and every unit's winner (a global t_index, or -2 for gDNA)."""
    from rigel.locus_partition import view_and_free

    rc = AbundanceEstimator(
        n_t, em_config=EMConfig(seed=seed, assignment_mode=mode, n_threads=1, iterations=200)
    )
    for t, n in unambig:
        rc.unambig_counts[t, _UNSPLICED_SENSE] = n
    em_data, loci, gdna_prior = _make_locus_em_data(
        units, log_liks_per_unit=log_liks, num_transcripts=n_t, rc=rc, include_gdna=include_gdna
    )
    part = view_and_free(em_data, loci)[0]
    out = rc.run_batch_locus_em_partitioned(
        [part],
        [loci[0].transcript_indices],
        gdna_prior,
        emit_locus_stats=True,
        emit_assignments=True,
    )
    return rc.em_counts.sum(axis=1), float(out[0]), rc.locus_stats[0], np.asarray(out[3])


def _rounded_within_the_locus(values):
    """The rule's reference: floors, then the units still owed to the largest remainders (a tie to the
    larger value, then the lower index), so the integers sum exactly to the values' own total."""
    v = np.asarray(values, dtype=np.float64)
    out = np.floor(v)
    short = int(round(v.sum() - out.sum()))
    for i in sorted(range(len(v)), key=lambda i: (-(v[i] - out[i]), -v[i], i))[:short]:
        out[i] += 1
    return out


def _mosaic_locus(n_units, n_t, seed):
    """Units over random subsets of `n_t` transcripts, each candidate with its own log-likelihood, so the
    posteriors differ from unit to unit."""
    rng = np.random.default_rng(seed)
    units, liks = [], []
    for _ in range(n_units):
        k = int(rng.integers(1, n_t + 1))
        ts = sorted(rng.choice(n_t, size=k, replace=False).tolist())
        units.append(ts)
        liks.append(rng.normal(0.0, 1.0, size=k).tolist())
    return units, liks


#: Every unit's shared candidates come first and the units that can go only one way come last, so the
#: draw's re-weighting is weakest where it matters: the order that strands units and makes the repair work.
_ORDERED_AGAINST_THE_DRAW = [[0, 1]] * 2000 + [[1, 2]] * 40 + [[0, 2]] * 7

_WHOLE_COUNT_FIXTURES = {
    "ordered_against_the_draw": dict(
        units=_ORDERED_AGAINST_THE_DRAW, unambig=((0, 995.0), (1, 5.0))
    ),
    "with_gdna": dict(
        units=[[0, 1]] * 300 + [[1]] * 50 + [[0, 1, 2]] * 100,
        unambig=((0, 200.0), (1, 40.0), (2, 3.0)),
        include_gdna=True,
    ),
    "mosaic": dict(
        units=_mosaic_locus(800, 6, seed=3)[0],
        log_liks=_mosaic_locus(800, 6, seed=3)[1],
        n_t=6,
        unambig=((0, 90.0), (1, 30.0), (2, 12.0), (4, 2.0)),
    ),
    # Every remainder is under a half, so rounding each count on its own gives the locus one whole count
    # fewer than it has fragments: only rounding within the locus keeps the total exact.
    "remainders_all_under_half": dict(
        units=[[0, 1, 2]] * 10, unambig=((0, 34.0), (1, 33.0), (2, 33.0))
    ),
}


class TestWholeCounts:
    """``assignment_mode="sample"``: every fragment to one component, count first.

    Each component's fractional count — every transcript and the locus's gDNA — is rounded within the locus,
    then each fragment is drawn from its own posterior, re-weighted toward the components still short of
    their count, and a fragment left with every candidate full is repaired onto the counts. So the whole
    counts are the fractional counts rounded, whatever the seed; only which fragment goes where is drawn.
    """

    @pytest.mark.parametrize("fixture", sorted(_WHOLE_COUNT_FIXTURES))
    def test_whole_counts_are_the_fractional_counts_rounded_within_the_locus(self, fixture):
        kw = _WHOLE_COUNT_FIXTURES[fixture]
        frac_t, frac_g, _, _ = _one_locus(mode="fractional", **kw)
        frac = np.append(frac_t, frac_g)
        want = _rounded_within_the_locus(frac)
        assert np.all(np.abs(want - frac) < 1.0) and want.sum() == round(frac.sum()), (
            "the reference is no rounding"
        )
        stranded = 0
        for seed in range(4):
            t, g, stats, _ = _one_locus(mode="sample", seed=seed, **kw)
            got = np.append(t, g)
            assert stats["assignment_unrepaired"] == 0
            stranded += stats["assignment_stranded"]
            np.testing.assert_array_equal(got, want, err_msg=f"{fixture}, seed {seed}")
        if fixture == "ordered_against_the_draw":
            assert stranded > 0, "the draw stranded nothing, so the repair was never exercised here"

    def test_each_count_is_within_one_of_its_fraction_when_rounding_is_unreachable(
        self,
    ):
        """Largest remainder can round a set of components past the fragments that can reach it: here a fragment
        split half and half between two components, both rounded up. The exact counts are then impossible, but a
        count within one of every fractional count never is (the posterior is itself such an assignment, and flow
        integrality makes an integral one), and the repair's fallback must find it."""
        units = [[0, 1], [2, 3, 4, 5], [2], [2, 7, 8], [5], [4, 6]]
        unambig = ((7, 1.0), (8, 1.0), (9, 1.0), (10, 2.0))
        frac, _, _, _ = _one_locus(units, mode="fractional", n_t=11, unambig=unambig)
        lo, hi = np.floor(frac), np.ceil(frac)
        unreachable = 0
        for seed in range(6):
            whole, g, stats, _ = _one_locus(
                units, mode="sample", seed=seed, n_t=11, unambig=unambig
            )
            unreachable += stats["assignment_unrepaired"]
            assert np.all((whole >= lo) & (whole <= hi)), (
                f"seed {seed}: {whole} outside [{lo}, {hi}]"
            )
            assert whole.sum() + g == len(units)
        assert unreachable > 0, (
            "the exact targets were reachable here, so the fallback was never exercised"
        )

    def test_a_minority_under_one_percent_on_every_fragment_keeps_its_count(self):
        """A share that is small on every fragment is not small in total, and only the total shows whether a
        transcript is real, so no per-fragment floor may drop it."""
        units, unambig = [[0, 1]] * 2000, ((0, 995.0), (1, 5.0))
        frac, _, _, _ = _one_locus(units, mode="fractional", unambig=unambig)
        assert frac[1] / 2000 < 0.01, "the minority's posterior on each fragment must be under 1 %"
        assert frac[1] >= 5.0, "and its fractional count large enough that zero is plainly wrong"
        whole, _, _, _ = _one_locus(units, mode="sample", unambig=unambig)
        assert whole[1] == _rounded_within_the_locus(frac)[1] > 0

    def test_a_transcript_expecting_under_half_a_fragment_gets_none(self):
        """Transcript 2 shares one unit with transcript 0. Its 100 deterministic fragments keep it live, so its
        share of that unit is a real expectation (about 0.14), not a dead component's residue."""
        units, unambig = [[0, 1]] * 100 + [[0, 2]], ((0, 500.0), (1, 50.0), (2, 100.0))
        frac, _, _, _ = _one_locus(units, mode="fractional", unambig=unambig)
        assert 0.0 < frac[2] < 0.5
        whole, _, _, _ = _one_locus(units, mode="sample", unambig=unambig)
        assert whole[2] == 0.0

    def test_the_counts_do_not_depend_on_the_seed_only_which_fragment_goes_where(self):
        kw = _WHOLE_COUNT_FIXTURES["mosaic"]
        runs = [_one_locus(mode="sample", seed=seed, **kw) for seed in range(5)]
        for t, g, _, _ in runs[1:]:
            np.testing.assert_array_equal(t, runs[0][0])
            assert g == runs[0][1]
        winners = [w for _, _, _, w in runs]
        assert any(not np.array_equal(winners[0], w) for w in winners[1:]), (
            "five seeds drew the same fragment for every transcript: nothing here is being drawn"
        )

    def test_the_first_fragment_and_the_last_are_drawn_with_the_same_odds(self):
        """For identical fragments the re-weighted draw is an urn: every transcript's rounded count in balls,
        drawn without replacement, so every fragment — the first or the last — goes to a transcript with
        probability count / fragments. A draw that ignored what each transcript is still owed would give the
        early fragments the posterior's odds and leave the last ones whatever is left."""
        units, unambig = [[0, 1]] * 20, ((0, 30.0), (1, 70.0))
        frac, _, _, _ = _one_locus(units, mode="fractional", unambig=unambig)
        odds = _rounded_within_the_locus(frac)[0] / len(units)
        assert 0.2 < odds < 0.8, "the fixture needs a genuinely shared split"
        n = 400
        first = last = 0
        for seed in range(n):
            _, _, _, winners = _one_locus(units, mode="sample", seed=seed, unambig=unambig)
            first += winners[0] == 0
            last += winners[-1] == 0
        tol = 4.0 * np.sqrt(
            odds * (1.0 - odds) / n
        )  # four standard errors of a binomial proportion
        assert abs(first / n - odds) < tol, (first / n, odds)
        assert abs(last / n - odds) < tol, (last / n, odds)

    def test_every_fragment_goes_to_exactly_one_of_its_own_candidates(self):
        kw = _WHOLE_COUNT_FIXTURES["with_gdna"]
        t, g, _, winners = _one_locus(mode="sample", seed=7, **kw)
        units = kw["units"]
        assert len(winners) == len(units)
        for u, w in zip(units, winners):
            assert w in set(u) | {-2}, f"a unit over {u} went to {w}"
        assert np.all(t == np.floor(t)) and g == np.floor(g)
        assert t.sum() + g == len(units)

    def test_sample_mode_deterministic_with_same_seed(self):
        """Same seed → the same fragment for every transcript, not only the same counts."""
        kw = _WHOLE_COUNT_FIXTURES["mosaic"]
        a = _one_locus(mode="sample", seed=42, **kw)
        b = _one_locus(mode="sample", seed=42, **kw)
        np.testing.assert_array_equal(a[3], b[3])
        np.testing.assert_array_equal(a[0], b[0])

    def test_total_counts_preserved_in_both_modes(self):
        for mode in ["fractional", "sample"]:
            rc = AbundanceEstimator(3, em_config=EMConfig(seed=42, assignment_mode=mode))
            rc.unambig_counts[0, _UNSPLICED_SENSE] = 50.0
            bundle = _make_locus_em_data(
                [[0, 1]] * 300,
                num_transcripts=3,
                rc=rc,
            )
            _run_and_assign(rc, bundle, em_iterations=10)
            total = rc.em_counts.sum()
            assert total == pytest.approx(300.0, abs=1e-9), f"mode={mode} lost fragments"

    def test_an_argmax_assignment_mode_is_refused(self):
        with pytest.raises(ValueError, match="assignment mode"):
            EMConfig(assignment_mode="map")


# ── The native batch locus EM wrapper, on the production path ────────────────────────────────────


def _partition(
    *,
    n_units: int,
    log_liks: tuple[float, ...],
    gdna_log_lik: float = -np.inf,
    gdna_excluded: bool = False,
):
    n_t = len(log_liks)
    offsets = np.arange(n_units + 1, dtype=np.int64) * n_t
    return em_partition(
        offsets,
        np.tile(np.arange(n_t, dtype=np.int32), n_units),
        np.tile(np.asarray(log_liks, dtype=np.float32), n_units),
        np.ones(n_units * n_t, dtype=np.float32),
        np.zeros(n_units * n_t, dtype=np.uint8),
        np.full(n_units, 1 if gdna_excluded else 0, dtype=np.uint8),
        np.full(n_units, gdna_log_lik, dtype=np.float32),
        np.full(n_units, -np.inf, dtype=np.float32),  # no unit has an intergenic place
    )


def _estimator(n_t: int, *, mode: str = "vbem") -> AbundanceEstimator:
    est = AbundanceEstimator(
        num_transcripts=n_t,
        em_config=EMConfig(
            mode=mode,
            iterations=200,
            convergence_delta=1e-9,
            assignment_mode="fractional",
            seed=0,
        ),
    )
    return est


@pytest.mark.parametrize("mode,advantage", [("vbem", 0.0625), ("map", 1.0)])
def test_profile_distinguishes_the_incoming_step_from_the_next_step(mode, advantage):
    """For five identical units, replay one accelerated iteration on a single RNA share and verify
    that profiling records the incoming stabilizing step separately from the post-convergence step."""
    from scipy.special import digamma, expit, logit

    est = AbundanceEstimator(
        num_transcripts=2,
        em_config=EMConfig(mode=mode, iterations=3, convergence_delta=1.0, n_threads=1),
    )
    est.run_batch_locus_em_partitioned(
        partitions=[_partition(n_units=5, log_liks=(0.0, -advantage))],
        locus_transcript_indices=[np.array([0, 1], dtype=np.int32)],
        gdna_prior_count=np.zeros(1),
        emit_locus_stats=True,
    )
    (row,) = est.locus_stats

    def step(p):
        log_odds = digamma(5 * p) - digamma(5 * (1 - p)) if mode == "vbem" else logit(p)
        return expit(log_odds + advantage)

    first = step(0.5)
    second = step(first)
    s = row["squarem_step_scale_mean"]
    assert s > 1 and row["squarem_iterations"] == 1
    assert row["squarem_rejected_count"] == 0
    # Replay the component-wise safe-projected proposal for the two-component share vector.
    s0 = np.array([0.5, 0.5], dtype=np.float64)
    s1 = np.array([first, 1.0 - first], dtype=np.float64)
    s2 = np.array([second, 1.0 - second], dtype=np.float64)
    if mode == "vbem":
        s0, s1, s2 = 5.0 * s0, 5.0 * s1, 5.0 * s2
    r = s1 - s0
    v = (s2 - s1) - r
    prop_vec = s0 + 2.0 * s * r + (s * s) * v
    floor = 1e-300 if mode == "vbem" else 0.0
    prop_vec = np.where(prop_vec > floor, prop_vec, np.maximum(0.5 * s2, floor))
    if mode == "vbem":
        # VBEM stabilizing E-step uses unnormalised alpha = prop_vec
        log_odds = digamma(prop_vec[0]) - digamma(prop_vec[1])
        accepted = float(expit(log_odds + advantage))
        incoming = float(prop_vec[0] / prop_vec.sum())
    else:
        prop_vec /= prop_vec.sum()
        incoming = float(prop_vec[0])
        accepted = float(step(incoming))
    assert 0.0 < incoming < 1.0
    # Each share has a complementary share, hence the factor of two.
    assert row["squarem_final_delta"] == pytest.approx(2 * abs(accepted - 0.5), abs=1e-10)
    assert row["squarem_incoming_residual"] == pytest.approx(
        2 * abs(accepted - incoming), abs=1e-10
    )
    assert row["em_fixed_point_residual"] == pytest.approx(
        2 * abs(step(accepted) - accepted), abs=1e-10
    )
    assert row["squarem_incoming_residual"] != pytest.approx(row["em_fixed_point_residual"])
    assert row["squarem_stop_reason"] == "tolerance"
    assert est.iteration_limit_loci == 0


@pytest.mark.parametrize("profile", [False, True])
@pytest.mark.parametrize("delta,limited", [(0.0, 1), (10.0, 0)])
def test_iteration_limit_count_is_available_without_profiling(profile, delta, limited):
    est = AbundanceEstimator(
        num_transcripts=2, em_config=EMConfig(iterations=3, convergence_delta=delta, n_threads=2)
    )
    assert est.iteration_limit_loci == 0
    for n in (1, 2):
        est.run_batch_locus_em_partitioned(
            partitions=[_partition(n_units=5, log_liks=(0.0, -0.1))],
            locus_transcript_indices=[np.array([0, 1], dtype=np.int32)],
            gdna_prior_count=np.array([0.0], dtype=np.float64),
            emit_locus_stats=profile,
        )
        assert est.iteration_limit_loci == n * limited
        if profile:
            assert (
                sum(r["squarem_stop_reason"] == "iteration_limit" for r in est.locus_stats)
                == n * limited
            )
        else:
            assert est.locus_stats is None


@pytest.mark.parametrize("profile", [False, True])
@pytest.mark.parametrize("mode", ["vbem", "map"])
def test_vbem_and_map_emit_clean_count_columns_and_iteration_limit(profile, mode):
    est = _estimator(3, mode=mode)
    result = est.run_batch_locus_em_partitioned(
        partitions=[_partition(n_units=16, log_liks=(0.0, 0.0))],
        locus_transcript_indices=[np.array([0, 1], dtype=np.int32)],
        gdna_prior_count=np.zeros(1),
        emit_locus_stats=profile,
    )
    assert len(result) == 3
    assert est.iteration_limit_loci == 0
    assert (est.locus_stats is not None) == profile
    index = _make_index()
    df = est.get_counts_df(index)
    np.testing.assert_allclose(df["count"], [8, 8, 0])
    assert {
        "alias_id",
        "alias_count",
        "end_group_id",
        "end_group_count",
        "evidence_id",
        "evidence_count",
        "removed_by_evidence",
    }.isdisjoint(df.columns)


@pytest.mark.parametrize("emit", [False, True])
def test_synthetic_mask_is_independent_of_class_mass_output(emit):
    est = AbundanceEstimator(
        num_transcripts=2,
        em_config=EMConfig(mode="vbem", assignment_mode="fractional"),
        is_synthetic=np.array([False, True]),
    )
    result = est.run_batch_locus_em_partitioned(
        partitions=[_partition(n_units=5, log_liks=(0.0, 0.0))],
        locus_transcript_indices=[np.array([0, 1], dtype=np.int32)],
        gdna_prior_count=np.zeros(1),
        emit_class_mass=emit,
    )
    assert len(result) == (4 if emit else 3)
    if emit:
        np.testing.assert_allclose(result[-1], np.tile([0.5, 0.5, 0, 0], (5, 1)))


@pytest.mark.parametrize("profile", [False, True])
def test_squarem_iteration_limit_is_reported_across_batches(profile):
    est = AbundanceEstimator(
        num_transcripts=2,
        em_config=EMConfig(mode="vbem", iterations=1, convergence_delta=1e-12),
    )
    est.unambig_counts[:, _UNSPLICED_SENSE] = [4.0, 3.0]
    for n in (1, 2):
        est.run_batch_locus_em_partitioned(
            partitions=[_partition(n_units=85, log_liks=(0.0, -0.1))],
            locus_transcript_indices=[np.array([0, 1], dtype=np.int32)],
            gdna_prior_count=np.zeros(1),
            emit_locus_stats=profile,
        )
        assert est.iteration_limit_loci == n
        if profile:
            assert all(row["squarem_stop_reason"] == "iteration_limit" for row in est.locus_stats)


def test_equal_rna_likelihoods_split_evenly():
    n_units = 100
    est = _estimator(2, mode="map")
    total_gdna, locus_rna, locus_gdna = est.run_batch_locus_em_partitioned(
        partitions=[_partition(n_units=n_units, log_liks=(0.0, 0.0))],
        locus_transcript_indices=[np.array([0, 1], dtype=np.int32)],
        gdna_prior_count=np.array([0.0], dtype=np.float64),
    )

    assert total_gdna == pytest.approx(0.0)
    assert locus_gdna[0] == pytest.approx(0.0)
    assert locus_rna[0] == pytest.approx(n_units)
    np.testing.assert_allclose(est.em_counts.sum(axis=1), [50.0, 50.0], atol=1e-6)


def test_enabled_gdna_component_absorbs_likelihood_mass_without_prior_count():
    n_units = 80
    est = _estimator(2, mode="map")
    total_gdna, locus_rna, locus_gdna = est.run_batch_locus_em_partitioned(
        partitions=[_partition(n_units=n_units, log_liks=(-1.0, -1.0), gdna_log_lik=0.0)],
        locus_transcript_indices=[np.array([0, 1], dtype=np.int32)],
        gdna_prior_count=np.array([0.0], dtype=np.float64),
    )

    assert total_gdna > 0.8 * n_units
    assert locus_gdna[0] == pytest.approx(total_gdna)
    assert locus_rna[0] + locus_gdna[0] == pytest.approx(n_units)


def test_gdna_effective_length_downweights_gdna_component():
    n_units = 100
    partition = _partition(n_units=n_units, log_liks=(0.0,), gdna_log_lik=0.0)

    est_short = _estimator(1, mode="map")
    _total_short, _rna_short, gdna_short = est_short.run_batch_locus_em_partitioned(
        partitions=[partition],
        locus_transcript_indices=[np.array([0], dtype=np.int32)],
        gdna_prior_count=np.array([0.0], dtype=np.float64),
        gdna_eff_len=np.array([1.0], dtype=np.float64),
    )

    est_long = _estimator(1, mode="map")
    _total_long, _rna_long, gdna_long = est_long.run_batch_locus_em_partitioned(
        partitions=[partition],
        locus_transcript_indices=[np.array([0], dtype=np.int32)],
        gdna_prior_count=np.array([0.0], dtype=np.float64),
        gdna_eff_len=np.array([100.0], dtype=np.float64),
    )

    assert gdna_long[0] < gdna_short[0]


def test_aggregate_rna_prior_reduces_gdna_share_without_isoform_floor():
    n_units = 100
    partition = _partition(n_units=n_units, log_liks=(0.0,), gdna_log_lik=0.0)

    est_unprior = _estimator(1, mode="map")
    _total_unprior, _rna_unprior, gdna_unprior = est_unprior.run_batch_locus_em_partitioned(
        partitions=[partition],
        locus_transcript_indices=[np.array([0], dtype=np.int32)],
        gdna_prior_count=np.array([0.0], dtype=np.float64),
        rna_prior_count=np.array([0.0], dtype=np.float64),
        gdna_eff_len=np.array([1.0], dtype=np.float64),
    )

    est_rna = _estimator(1, mode="map")
    _total_rna, _rna_rna, gdna_rna = est_rna.run_batch_locus_em_partitioned(
        partitions=[partition],
        locus_transcript_indices=[np.array([0], dtype=np.int32)],
        gdna_prior_count=np.array([0.0], dtype=np.float64),
        rna_prior_count=np.array([10.0], dtype=np.float64),
        gdna_eff_len=np.array([1.0], dtype=np.float64),
    )

    assert gdna_rna[0] < gdna_unprior[0]


def test_grouped_priors_inactive_without_structural_gdna_candidate():
    n_units = 40
    est = _estimator(1, mode="map")
    total_gdna, locus_rna, locus_gdna = est.run_batch_locus_em_partitioned(
        partitions=[
            _partition(n_units=n_units, log_liks=(0.0,), gdna_log_lik=0.0, gdna_excluded=True)
        ],
        locus_transcript_indices=[np.array([0], dtype=np.int32)],
        gdna_prior_count=np.array([100.0], dtype=np.float64),
        rna_prior_count=np.array([100.0], dtype=np.float64),
    )

    assert total_gdna == pytest.approx(0.0)
    assert locus_gdna[0] == pytest.approx(0.0)
    assert locus_rna[0] == pytest.approx(n_units)


def test_assignment_outputs_follow_partition_units():
    n_units = 5
    est = _estimator(2, mode="map")
    result = est.run_batch_locus_em_partitioned(
        partitions=[_partition(n_units=n_units, log_liks=(0.0, -4.0))],
        locus_transcript_indices=[np.array([0, 1], dtype=np.int32)],
        gdna_prior_count=np.array([0.0], dtype=np.float64),
        emit_assignments=True,
    )

    total_gdna, _locus_rna, _locus_gdna, winner_tid, winner_post, n_candidates = result
    assert total_gdna == pytest.approx(0.0)
    np.testing.assert_array_equal(winner_tid, np.zeros(n_units, dtype=np.int32))
    assert np.all(winner_post > 0.98)
    np.testing.assert_array_equal(n_candidates, np.full(n_units, 2, dtype=np.int16))


# ---------------------------------------------------------------------------
# Structural gDNA eligibility: native derives candidate availability from the
# partition itself, and ``gdna_prior_count`` does not gate the gDNA component.
# ---------------------------------------------------------------------------


def test_gdna_candidates_are_derived_from_the_partition():
    """A locus admits gDNA iff some unspliced unit carries a finite gDNA log-lik, whatever the
    prior count."""
    n_units = 20
    locus_t_lists = [np.array([0, 1], dtype=np.int32)]

    # All-spliced partition ⇒ no per-unit gDNA candidate.
    spliced_part = _partition(
        n_units=n_units, log_liks=(-1.0, -2.0), gdna_log_lik=-0.5, gdna_excluded=True
    )
    # Unspliced partition with finite gDNA log-liks ⇒ candidates.
    unspliced_part = _partition(
        n_units=n_units, log_liks=(-1.0, -2.0), gdna_log_lik=-0.5, gdna_excluded=False
    )
    # Unspliced but non-finite gDNA log-lik ⇒ no candidate.
    nogdna_part = _partition(
        n_units=n_units, log_liks=(-1.0, -2.0), gdna_log_lik=-np.inf, gdna_excluded=False
    )

    # All three with gdna_prior_count=0: only the unspliced+finite case produces gDNA assignments.
    g_spl, _, _ = _estimator(2, mode="map").run_batch_locus_em_partitioned(
        [spliced_part],
        locus_t_lists,
        np.zeros(1),
    )
    g_uns, _, _ = _estimator(2, mode="map").run_batch_locus_em_partitioned(
        [unspliced_part],
        locus_t_lists,
        np.zeros(1),
    )
    g_no, _, _ = _estimator(2, mode="map").run_batch_locus_em_partitioned(
        [nogdna_part],
        locus_t_lists,
        np.zeros(1),
    )

    assert g_spl == 0.0, "spliced partition has no gDNA candidates"
    assert g_no == 0.0, "non-finite gDNA log-liks ⇒ no gDNA candidates"
    assert g_uns > 0.0, (
        "unspliced+finite gDNA log-lik must admit the component even when gdna_prior_count == 0"
    )


def test_positive_gdna_prior_produces_finite_outputs():
    """A positive gDNA prior count produces finite, conserved outputs."""
    n_units = 30
    est = _estimator(2, mode="map")
    total_gdna, locus_rna, locus_gdna = est.run_batch_locus_em_partitioned(
        partitions=[_partition(n_units=n_units, log_liks=(-1.0, -2.0), gdna_log_lik=-1.0)],
        locus_transcript_indices=[np.array([0, 1], dtype=np.int32)],
        gdna_prior_count=np.array([5.0], dtype=np.float64),
    )

    # Outputs must be finite and sum to total fragments.
    assert np.isfinite(total_gdna)
    assert np.isfinite(locus_rna).all() and np.isfinite(locus_gdna).all()
    assert total_gdna >= 0.0
    # Conservation up to assignment fractional remainder.
    assigned = float(locus_rna[0]) + float(locus_gdna[0])
    assert assigned == pytest.approx(30.0, rel=1e-9)


# ── every RNA component gets its share of the RNA prior ──────────────────────────────────────────
#
# The RNA pseudocount is distributed over the locus's RNA components in proportion to the evidence
# each already carries, and no component is singled out for zero: whether the annotation asserts a
# given RNA component is no fact about the locus's composition, so the allocation does not read it.
# Withholding the share from any component (for example, the synthetic spans) would make the prior's factor
# un-common over the pool, so the prior alone would redistribute RNA between entities the data cannot
# distinguish. These gates pin the rule and its one guard: a component with no evidence cannot be
# revived by prior mass, because the weights are the evidence.


def _run(est, partition, t_idx, *, rna_prior=0.0, gdna_prior=0.0):
    return est.run_batch_locus_em_partitioned(
        partitions=[partition],
        locus_transcript_indices=[np.asarray(t_idx, dtype=np.int32)],
        gdna_prior_count=np.array([gdna_prior], dtype=np.float64),
        rna_prior_count=np.array([rna_prior], dtype=np.float64),
    )


def _mixed_partition(unique: tuple[int, ...], shared: int, gdna_log_lik: float = -np.inf):
    """One locus: ``unique[t]`` fragments compatible with transcript ``t`` alone, then ``shared``
    fragments compatible with every transcript, all at log-likelihood 0."""
    cands = [[t] for t, n in enumerate(unique) for _ in range(n)]
    cands += [list(range(len(unique)))] * shared
    offsets = np.cumsum([0] + [len(c) for c in cands]).astype(np.int64)
    flat = np.concatenate([np.asarray(c, dtype=np.int32) for c in cands])
    n_units, n_cand = len(cands), flat.shape[0]
    return em_partition(
        offsets,
        flat,
        np.zeros(n_cand, dtype=np.float32),
        np.ones(n_cand, dtype=np.float32),
        np.zeros(n_cand, dtype=np.uint8),
        np.zeros(n_units, dtype=np.uint8),
        np.full(n_units, gdna_log_lik, dtype=np.float32),
        np.full(n_units, -np.inf, dtype=np.float32),  # no unit has an intergenic place
    )


def _yield_estimator(yields, *, mode: str) -> AbundanceEstimator:
    return AbundanceEstimator(
        num_transcripts=len(yields),
        em_config=EMConfig(
            mode=mode, iterations=200, convergence_delta=1e-9, assignment_mode="fractional", seed=0
        ),
        geometry=_lengths(yields),
    )


@pytest.mark.parametrize("mode", ["map", "vbem"])
def test_the_split_is_invariant_to_a_common_thinning_of_every_yield(mode):
    """Capture thins the yield of every component in a locus; thinned by one factor, no count may move,
    because the E-step reads each component's count against its yield and only the ratios within the
    locus decide. A floor on the yield breaks it: clamping a 300 bp yield thinned a thousandfold to
    1 bp moves the split of the shared fragments."""

    def counts(scale):
        est = _yield_estimator([300.0 * scale, 3000.0 * scale], mode=mode)
        _run(est, _mixed_partition((100, 100), 200), [0, 1])
        return est.em_counts.sum(axis=1)

    full, thinned = counts(1.0), counts(1e-3)
    assert full[0] > 100.0 and full[1] > 100.0, full  # the shared fragments are split, not dumped
    np.testing.assert_allclose(thinned, full, rtol=1e-9)


@pytest.mark.parametrize("mode", ["map", "vbem"])
def test_a_transcript_with_no_start_position_cannot_emit(mode):
    """A transcript shorter than every fragment has a yield of exactly 0 and emits nothing: its share of
    every fragment is 0, not the share of a floored 1 bp yield, which would make it the densest component
    in the locus and hand it every shared fragment. The fragments go to the components that can emit; a
    fragment no component can emit is left unassigned, and nothing is NaN."""
    est = _yield_estimator([0.0, 1000.0], mode=mode)
    est.run_batch_locus_em_partitioned(
        partitions=[_mixed_partition((100, 0), 200)],
        locus_transcript_indices=[np.array([0, 1], dtype=np.int32)],
        gdna_prior_count=np.array([0.0], dtype=np.float64),
        rna_prior_count=np.array([0.0], dtype=np.float64),
        emit_locus_stats=True,
    )
    np.testing.assert_allclose(est.em_counts.sum(axis=1), [0.0, 200.0], atol=1e-9)
    assert np.isfinite(
        est.locus_stats[0]["final_data_loglik"]
    )  # the unemittable rows are outside it

    est = _yield_estimator([0.0], mode=mode)
    _t, rna, gdna = est.run_batch_locus_em_partitioned(
        partitions=[_mixed_partition((0,), 100, gdna_log_lik=0.0)],
        locus_transcript_indices=[np.array([0], dtype=np.int32)],
        gdna_prior_count=np.array([0.0], dtype=np.float64),
        gdna_eff_len=np.array([100.0], dtype=np.float64),
    )
    assert gdna[0] == pytest.approx(100.0) and rna[0] == pytest.approx(0.0)

    est = _yield_estimator([0.0], mode=mode)
    _t, rna, gdna = _run(est, _mixed_partition((0,), 100), [0])
    assert rna[0] == 0.0 and gdna[0] == 0.0
    assert np.all(np.isfinite(est.em_counts)) and est.em_counts.sum() == 0.0


_SHAPES = {
    # every component holds fragments only it can explain, so none is pruned and the within-RNA
    # split is genuinely at stake
    "tied2": ((100, 100), 0),
    "shared2": ((60, 60), 80),
    "skewed3": ((60, 40, 20), 80),
    "wide4": ((50, 40, 30, 20), 60),
}


def _counts_against_prior(shape, *, mode, priors=(0.0, 500.0)):
    """The same locus solved at two RNA-prior magnitudes. No gDNA candidate anywhere
    (`_mixed_partition`'s default `gdna_log_lik = -inf`), so `theta` normalises over the RNA
    components alone and the prior's only possible effect is the one under test."""
    unique, shared = shape
    part = _mixed_partition(unique, shared)
    out = []
    for rna_prior in priors:
        est = _estimator(len(unique), mode=mode)
        _run(est, part, list(range(len(unique))), rna_prior=rna_prior)
        out.append(est.em_counts.sum(axis=1).copy())
    return out


@pytest.mark.parametrize("shape", list(_SHAPES), ids=list(_SHAPES))
def test_the_rna_prior_moves_no_components_share_of_the_rna_pool_under_map(shape):
    """The rule's promise, where it is exactly true.

    The RNA pseudocount reaches every RNA component as the same factor `(1 + rna_prior/rna_count)`,
    and under MAP `theta` is proportional to those counts, so the factor cancels and no prior magnitude
    can move the result. A per-component eligibility test breaks it: hold one component out and the
    factor stops being common, and since the withheld factor compounds once per M-step, on a tied
    two-component locus the held-out component loses essentially all of its mass.

    Cancel the common factor analytically so `theta` stays bit for bit where it was.
    """
    none, large = _counts_against_prior(_SHAPES[shape], mode="map")
    np.testing.assert_array_equal(
        large, none, err_msg=f"the RNA prior redistributed the RNA pool: {none} -> {large}"
    )


@pytest.mark.parametrize("shape", list(_SHAPES), ids=list(_SHAPES))
def test_under_vbem_the_prior_moves_the_split_only_by_the_digamma_correction(shape):
    """The same claim under the shipped mode, where it is exact only in the limit, with a derived bound.

    VBEM's M-step is `theta_i ∝ exp(psi(alpha_i))`, which is not scale-equivariant, so a common factor
    `c = 1 + rna_prior/rna_count` on every RNA alpha does not cancel the way it does under MAP. With
    `psi(x) = log x − 1/(2x) + O(x^-2)`,

        psi(c·alpha_i) − psi(alpha_i) = log c + (1 − 1/c)/(2·alpha_i) + O(alpha_i^-2)

    and `log c` is common, so it normalises away. What is left is a per-component residual
    `(1 − 1/c)/(2·alpha_i)`, largest at the smallest alpha and bounded by `1/(2·alpha_min)` since
    `c ≥ 1`. So the uniformity of the allocation survives; only the M-step's own nonlinearity moves
    the shares, by an amount that vanishes as the locus deepens, where an eligibility test moves a
    component by its whole mass.
    """
    none, large = _counts_against_prior(_SHAPES[shape], mode="vbem")
    share_none, share_large = none / none.sum(), large / large.sum()
    bound = 1.0 / (2.0 * none.min())
    moved = np.abs(share_large / share_none - 1.0)
    assert moved.max() <= bound, (
        f"the prior moved a share by {moved.max():.3e}, beyond the digamma residual's "
        f"bound 1/(2·alpha_min) = {bound:.3e}: {none} -> {large}"
    )


@pytest.mark.parametrize("mode", ["map", "vbem"])
def test_a_synthetic_span_loses_to_the_transcript_it_spans(mode):
    """The RNA prior reaches every RNA component as the same factor, so it does nothing to make a
    synthetic span decay; the decay rests on the likelihood alone, which suffices. A synthetic span is
    longer than the transcript it spans, so at equal per-fragment likelihood its yield ratio
    `kappa = w_N/w_T` is strictly below 1 and a component with no evidence of its own decays
    geometrically at that rate.

    Component 1 here explains nothing component 0 does not, and its yield is 10× longer. It must lose
    the shared mass even with a large RNA prior in play.
    """
    est = _yield_estimator([1000.0, 10000.0], mode=mode)
    _run(
        est,
        _partition(n_units=200, log_liks=(0.0, 0.0), gdna_log_lik=-2.0),
        [0, 1],
        rna_prior=100.0,
        gdna_prior=10.0,
    )
    counts = est.em_counts.sum(axis=1)
    assert counts[1] < 0.01 * counts.sum(), (
        f"a synthetic span with no evidence of its own kept mass: {counts}"
    )


@pytest.mark.parametrize("mode", ["map", "vbem"])
def test_a_component_the_data_supports_keeps_its_mass(mode):
    """The counterpart of the test above, which a rule zeroing anything with a long yield would pass.
    Component 1 is the strictly better explanation here (a 10× longer yield against a likelihood
    advantage of `e^8`), and it must keep the mass."""
    est = _yield_estimator([1000.0, 10000.0], mode=mode)
    _run(
        est,
        _partition(n_units=200, log_liks=(-8.0, 0.0), gdna_log_lik=-8.0),
        [0, 1],
        rna_prior=100.0,
        gdna_prior=10.0,
    )
    counts = est.em_counts.sum(axis=1)
    assert counts[1] > 0.9 * counts.sum(), (
        f"a component with decisive likelihood support was suppressed anyway: {counts}"
    )


@pytest.mark.parametrize("mode", ["map", "vbem"])
def test_a_zero_evidence_component_is_not_revived_by_the_prior(mode):
    """The guard the rule keeps, and the reason the weights are the evidence rather than a flat
    share. `out[i]` is proportional to `raw[i]`, so `out[i] = 0` is an absorbing state that no prior
    magnitude escapes; the RNA pseudocount is a fragment count, tens to thousands on an expressed locus,
    so a flat share would hand every component far more than the ~0.16–0.47 alpha units at which one
    activates.

    Component 1 is unreachable: it is a candidate for no unit at all, so its warm start is 0.
    """
    part = _mixed_partition((200, 0), 0, gdna_log_lik=-2.0)
    est = _yield_estimator([1000.0, 1000.0], mode=mode)
    _run(est, part, [0, 1], rna_prior=5000.0, gdna_prior=10.0)
    counts = est.em_counts.sum(axis=1)
    assert counts[1] == 0.0, f"a component with no evidence was revived by prior mass: {counts}"


# The per-M-step identity this rests on is gated in C++: for a given raw_counts vector,
# `apply_grouped_prior_update` (`em_prior.h`, reached by the test-only binding of that name) makes the RNA
# components sum to `rna_count + rna_prior`, so the RNA prior is redistributed within the RNA pool. Gate:
# tests/native/test_grouped_prior_update.py.
#
# It is a per-M-step identity, not an end-to-end one. End to end the gDNA total depends on
# `rna_prior`, since setting the gDNA:RNA split is the prior's purpose and a larger RNA prior shifts
# theta, hence the E-step, hence the next iteration's `gdna_count`; so the library gDNA fraction is
# not invariant to `rna_prior`.


# ── The warm start: what the EM's initial ``theta`` is derived from ─────────────────────
#
# The EM has one warm start. It seeds ``theta`` with each component's unambiguous total plus a
# coverage-weighted share of the ambiguous fragments, then projects that seed through the calibration
# prior. A seed of zero would be no start: under the evidence-proportional rule ``out[i]`` is
# proportional to ``raw[i]``, so it yields an all-zero RNA pool and the whole locus goes to gDNA
# (``theta = 0`` is absorbing). The helpers carry a ``_warm_start_`` prefix because the block above
# defines its own ``_partition`` / ``_estimator`` / ``_run`` with different defaults.


def _warm_start_partition(
    *,
    n_units: int,
    log_liks: tuple[float, ...],
    gdna_log_lik: float = -50.0,
    coverage: tuple[float, ...] | None = None,
):
    """The default finite gDNA term keeps both pools available. Use -inf
    to exercise a locus with no DNA candidate. The coverage weight
    defaults to one per transcript in each unit."""
    n_t = len(log_liks)
    offsets = np.arange(n_units + 1, dtype=np.int64) * n_t
    return em_partition(
        offsets,
        np.tile(np.arange(n_t, dtype=np.int32), n_units),
        np.tile(np.asarray(log_liks, dtype=np.float32), n_units),
        np.tile(np.asarray(coverage or (1.0,) * n_t, dtype=np.float32), n_units),
        np.zeros(n_units * n_t, dtype=np.uint8),
        np.zeros(n_units, dtype=np.uint8),
        np.full(n_units, gdna_log_lik, dtype=np.float32),
        np.full(n_units, -np.inf, dtype=np.float32),  # no unit has an intergenic place
    )


def _warm_start_estimator(n_t: int, *, mode: str = "vbem"):
    est = AbundanceEstimator(
        num_transcripts=n_t,
        em_config=EMConfig(
            mode=mode,
            iterations=500,
            convergence_delta=1e-10,
            assignment_mode="fractional",
            seed=0,
        ),
    )
    return est


def _warm_start_run(
    est,
    partition,
    t_idx,
    *,
    weight=None,
    rna_prior=0.0,
    gdna_prior=0.0,
    iterations=500,
):
    est.em_config = dataclasses.replace(est.em_config, iterations=iterations)
    est.run_batch_locus_em_partitioned(
        partitions=[partition],
        locus_transcript_indices=[np.asarray(t_idx, dtype=np.int32)],
        gdna_prior_count=np.array([gdna_prior], dtype=np.float64),
        rna_prior_count=np.array([rna_prior], dtype=np.float64),
        rna_prior_weight=None if weight is None else np.asarray(weight, dtype=np.float64),
    )
    return est.em_counts.sum(axis=1)


# ──────────────────────────────────────────────────────────────────────────────
# The per-transcript RNA prior weight, and the coverage seed
# ──────────────────────────────────────────────────────────────────────────────


def test_the_weight_moves_the_converged_split_into_the_weights_ratio():
    """Two components whose likelihoods are identical, so the data cannot separate them and only the
    prior determines where mass belongs. At the fixed point ``theta_i`` is proportional to ``raw_i + a_i``;
    with flat likelihoods ``raw_i`` is itself proportional to ``theta_i``, so the algebra collapses to
    ``theta_i = a_i / Σa``, the weights' ratio."""
    part = _warm_start_partition(n_units=100, log_liks=(0.0, 0.0))
    flat = _warm_start_run(_warm_start_estimator(2), part, [0, 1], rna_prior=40.0)
    tilted = _warm_start_run(
        _warm_start_estimator(2), part, [0, 1], weight=[3.0, 1.0], rna_prior=40.0
    )

    assert flat[0] == pytest.approx(flat[1], rel=1e-6), (
        "flat likelihoods must split evenly with no weight"
    )
    assert tilted[0] / tilted[1] == pytest.approx(3.0, rel=0.05), (
        "the weight did not move the converged split into its own ratio"
    )


def test_the_split_is_monotone_in_the_weight_ratio():
    """A property rather than a number: the exact converged ratio is perturbed by the gDNA component
    sharing the locus, so pinning it to `w0/w1` would fit the fixture. The allocation guarantees
    direction and order: equal weights split evenly, and a heavier weight always takes strictly more."""
    part = _warm_start_partition(n_units=200, log_liks=(0.0, 0.0))
    ratios = [
        _warm_start_run(_warm_start_estimator(2), part, [0, 1], weight=[w, 1.0], rna_prior=25.0)
        for w in (0.25, 1.0, 3.0, 9.0)
    ]
    got = [float(o[0] / o[1]) for o in ratios]
    assert got[1] == pytest.approx(1.0, rel=1e-6), "equal weights did not split evenly"
    assert got == sorted(got), f"the split is not monotone in the weight ratio: {got}"
    assert got[0] < 1.0 < got[2] < got[3]


def test_the_coverage_weights_change_the_seed_but_not_a_unique_fixed_point():
    """The coverage weights change where the EM starts, not where it ends: when the fixed point is
    unique, seeds from two sets of weights converge to the same result. So the weights are shown on the
    iteration: truncated to a single pass the two seeds give visibly different results, and at
    convergence they agree. A test that only compared converged values could not distinguish weights that
    reach the seed from weights that do not, and the start-independence gate makes its starts through them.
    """
    kw = dict(weight=[3.0, 1.0], rna_prior=40.0, gdna_prior=5.0)

    def _one(coverage, iters):
        part = _warm_start_partition(n_units=100, log_liks=(0.0, -0.7), coverage=coverage)
        return _warm_start_run(_warm_start_estimator(2), part, [0, 1], iterations=iters, **kw)

    early_flat, early_tilted = _one((1.0, 1.0), 1), _one((1.0, 9.0), 1)
    assert not np.allclose(early_flat, early_tilted), "the coverage weights never reached the seed"

    late_flat, late_tilted = _one((1.0, 1.0), 500), _one((1.0, 9.0), 500)
    np.testing.assert_allclose(late_flat, late_tilted, rtol=1e-6)


@pytest.mark.parametrize("mode", ["map"])
@pytest.mark.parametrize("weight", [None, [0.0, 0.0]])
def test_rna_only_map_keeps_cold_start_independent_of_pooled_prior(mode, weight):
    # Both labels can explain every unit. Only one has coverage. Starting
    # the other must use the same relative seed at both prior magnitudes.
    part = _warm_start_partition(
        n_units=100, log_liks=(0.0, 0.0), gdna_log_lik=-np.inf, coverage=(1.0, 0.0)
    )

    def fit(prior):
        return _warm_start_run(
            _warm_start_estimator(2, mode=mode), part, [0, 1], weight=weight, rna_prior=prior
        )

    np.testing.assert_array_equal(fit(0.0), fit(500.0))


@pytest.mark.parametrize("mode", ["vbem", "map"])
def test_the_rna_prior_reaches_a_locus_with_no_gdna_candidate(mode):
    """Gating both pseudocounts on ``has_gdna`` would discard the whole RNA prior::

        gdna_prior = has_gdna ? ... : 0.0
        rna_prior  = has_gdna ? ... : 0.0     // <- discards the RNA prior too

    A locus with no gDNA candidate is one whose fragments are all spliced (a gDNA candidate is
    appended to every unspliced unit), so that would withhold the RNA prior from exactly the loci
    whose RNA is most certain. The shipped weights mask the defect, since the evidence-proportional
    rule enters as a common factor that cancels under normalisation; an informative per-component
    weight cancels nothing, so the gate runs both.
    """
    flat = (0.0, 0.0)
    part = _warm_start_partition(n_units=100, log_liks=flat, gdna_log_lik=-np.inf)
    weighted = _warm_start_run(
        _warm_start_estimator(2, mode=mode), part, [0, 1], weight=[3.0, 1.0], rna_prior=40.0
    )
    assert weighted[0] / weighted[1] == pytest.approx(3.0, rel=0.05), (
        "the RNA prior was discarded at a locus with no gDNA candidate"
    )
    # and the shipped weights cancel there, which is what masks the defect by default
    shipped = _warm_start_run(_warm_start_estimator(2, mode=mode), part, [0, 1], rna_prior=40.0)
    assert shipped[0] == pytest.approx(shipped[1], rel=1e-9)


@pytest.mark.parametrize("start", ["prior", "uniform"])
def test_the_em_has_one_warm_start(start):
    """The EM starts from the coverage seed and from nothing else, so a config that names a start is
    refused rather than run from another. A prior-only seed started every RNA component at exactly zero,
    which is absorbing, so a locus of unspliced fragments went wholly to gDNA; a uniform seed was only a
    test's second start, which the coverage weights now make."""
    with pytest.raises(TypeError, match="warm_start"):
        EMConfig(warm_start=start)


# ── A component the EM left at its floor takes nothing at assignment ─────────────────────────────


def test_a_component_at_its_floor_is_assigned_exactly_nothing():
    """Two transcripts share every unit, the second at e^-3 of the first's likelihood, so VBEM's
    evidence-proportional prior lets it die: the EM ends with its alpha at the floor. The assignment
    must give it no mass at all. Weighed at ``log(theta + 1e-300)`` it kept a posterior of about 1e-300
    per unit, and a fractional run wrote it a count of about 1e-299, which a ``count > 0`` filter reads
    as expressed. With nothing assigned its mean posterior is undefined (NaN), and the live transcript
    and gDNA still hold every unit."""
    part = _warm_start_partition(n_units=200, log_liks=(0.0, -3.0), gdna_log_lik=-8.0)
    est = _warm_start_estimator(2)
    est.em_config = dataclasses.replace(est.em_config, iterations=2000)
    gdna, _, _ = est.run_batch_locus_em_partitioned(
        [part],
        [np.arange(2, dtype=np.int32)],
        np.array([1.0]),
        rna_prior_count=np.array([1.0]),
    )
    counts = est.em_counts.sum(axis=1)
    assert counts[1] == 0.0, f"the dead component was assigned {counts[1]!r}"
    assert counts[0] > 199.0
    assert counts.sum() + gdna == pytest.approx(200.0, rel=1e-12)
    mean = est.posterior_mean()
    assert np.isnan(mean[1]) and 0.0 < mean[0] <= 1.0


def test_an_unknown_assignment_mode_code_is_refused_by_the_native_em(monkeypatch):
    """The assignment-mode codes have one definition, in ``_em_impl``: the estimator maps the config's
    names onto the codes it reads from there, and the binding refuses a code it does not define rather
    than indexing the draw only sample mode fills. The config refuses an unknown name first, so the
    unknown code is planted in the estimator's own map."""
    import rigel.estimator as estimator_mod
    from rigel import native

    table = estimator_mod.ASSIGNMENT_MODE_CODES
    assert table == {"fractional": native.ASSIGN_FRACTIONAL, "sample": native.ASSIGN_SAMPLE}
    part = _warm_start_partition(n_units=20, log_liks=(0.0, -0.4))
    _warm_start_run(_warm_start_estimator(2), part, [0, 1])  # the control: a defined code runs
    for unknown in (max(table.values()) + 1, -1):
        monkeypatch.setitem(table, "fractional", unknown)
        with pytest.raises(ValueError, match="assignment_mode must be") as refused:
            _warm_start_run(_warm_start_estimator(2), part, [0, 1])
        assert str(refused.value).endswith(f"got {unknown}")


# ── The synthetic-span-vs-gDNA contest: theta_n = 0 is stable only while L_n >= L_g ──────────────


def _synthetic_span_locus(n_sense: int, n_anti: int, ss: float = 0.99):
    """One locus of unspliced fragments that only gDNA and the gene's synthetic span can explain: an
    intronic position, where no annotated isoform reaches. Every fragment is gDNA in truth. gDNA is
    strandless (½ either way); the synthetic span carries the library's strandedness."""
    ti, ll, gll = [], [], []
    for n, p_rna in ((n_sense, ss), (n_anti, 1.0 - ss)):
        for _ in range(int(n)):
            ti += [0, 1]  # [0] the annotated isoform, out of reach here; [1] the synthetic span
            ll += [-np.inf, float(np.log(p_rna))]
            gll.append(float(np.log(0.5)))
    n_units = int(n_sense + n_anti)
    return em_partition(
        np.arange(n_units + 1, dtype=np.int64) * 2,
        np.asarray(ti, dtype=np.int32),
        np.asarray(ll, dtype=np.float32),
        np.ones(n_units * 2, dtype=np.float32),
        np.zeros(n_units * 2, dtype=np.uint8),
        np.zeros(n_units, dtype=np.uint8),
        np.asarray(gll, dtype=np.float32),
        np.full(n_units, -np.inf, dtype=np.float32),  # no unit has an intergenic place
    )


def _synthetic_span_share(ratio: float, *, n: int = 20_000, gdna_prior: float = 0.0) -> float:
    """The synthetic span's share of ``n`` fragments that are all gDNA in truth, at ``L_g / L_n = ratio``."""
    L_n = 10_000.0
    est = AbundanceEstimator(
        2,
        em_config=EMConfig(
            mode="vbem",
            iterations=400,
            convergence_delta=1e-12,
            assignment_mode="fractional",
            seed=0,
        ),
        # the annotated isoform's own length is irrelevant here: it reaches no fragment in this locus
        geometry=_lengths([L_n * 10.0, L_n]),
    )
    est.run_batch_locus_em_partitioned(
        partitions=[_synthetic_span_locus(n // 2, n // 2)],
        locus_transcript_indices=[np.array([0, 1], dtype=np.int32)],
        gdna_prior_count=np.array([gdna_prior], dtype=np.float64),
        gdna_eff_len=np.array([L_n * ratio], dtype=np.float64),
    )
    return float(est.em_counts[1].sum()) / n


@pytest.mark.parametrize("ratio", [0.5, 1.0])
def test_a_synthetic_span_holding_nothing_decays_to_zero_as_the_longer_component(ratio):
    """The threshold is `L_g / L_n = 1`, derived, not chosen.

    Every fragment here is gDNA, so the only correct result is that the synthetic span holds none of
    them. While the span's effective length is at least the gDNA component's, `theta_n = 0` is the
    fixed point the EM reaches and stays at: the span's density is multiplied by `L_g/L_n <= 1` each
    iteration and collapses.
    """
    assert _synthetic_span_share(ratio) == pytest.approx(0.0, abs=1e-9)


@pytest.mark.parametrize(
    "ratio,expected",
    [(2.0, 0.3519), (6.223, 0.5269), (20.0, 0.8204)],
)
def test_a_synthetic_span_holding_nothing_grows_once_it_is_the_shorter_component(ratio, expected):
    """Past the threshold `theta_n = 0` is unstable: the synthetic span's density is multiplied by
    `L_g/L_n > 1` every iteration and climbs off zero, settling where the strand channel alone stops it.
    The shares here are the closed-form fixed point, so this gate pins the solver against the derivation
    rather than against a recorded run. `L_g` is the whole MultiLocus's opportunity and `L_n` one gene's
    span, so `L_g > L_n` is structural and grows with the component's gene count.

    Perturbation: dividing the synthetic span by the locus's `L_g` instead of its own length reads 0.0 on
    every row. Dropping the strand term leaves the contest degenerate and it goes to the corner, the
    shorter component taking everything: 1.0 at every ratio above 1, exactly 0.5 at 1, 0.0 below. So the
    strand channel does not open this channel, it only bounds it.
    """
    assert _synthetic_span_share(ratio) == pytest.approx(expected, abs=2e-3)


def test_the_gdna_pseudocount_bounds_the_synthetic_span_but_does_not_close_it():
    """The calibration's own gDNA count anchors `theta_g`, so it damps the climb. It is a bound, not a
    fix: the synthetic span still takes a large share.
    """
    free = _synthetic_span_share(6.223, gdna_prior=0.0)
    anchored = _synthetic_span_share(6.223, gdna_prior=10_000.0)  # half the locus's fragments
    assert anchored < free, "the gDNA pseudocount did not damp the synthetic span at all"
    assert anchored > 0.3, "the pseudocount closed a channel it can only bound"


def test_the_loci_table_sums_a_locus_s_transcripts_in_their_index_order():
    """``get_loci_df`` groups the transcripts by locus once, and each locus's sums still add its transcripts in
    index order, as a mask over every transcript selected them, so the table is bit-identical to the mask's.
    The order is visible here: 0.1 + 0.2 + 0.3 and 0.3 + 0.2 + 0.1 differ in the last bit."""
    from types import SimpleNamespace

    est = AbundanceEstimator(6)
    est.locus_id_per_transcript = np.array([0, 1, 0, 1, 0, 1], dtype=np.int32)
    synthetic = np.array([True, False, True, False, True, False])
    est.em_counts[[0, 2, 4], 0] = [0.1, 0.2, 0.3]  # locus 0's synthetic transcripts
    est.unambig_counts[[1, 3, 5], 0] = [0.1, 0.2, 0.3]  # locus 1's annotated ones
    est.locus_results = [
        dict(
            locus_id=lid,
            locus_span_bp=100,
            n_genes=1,
            n_em_fragments=0,
            rna_total=1.0,
            count_gdna=0.0,
            count_gdna_prior=0.0,
            count_rna_prior=0.0,
            has_gdna=True,
            gdna_em_effective_length=1.0,
        )
        for lid in (0, 1)
    ]
    index = SimpleNamespace(t_df=pd.DataFrame({"is_synthetic": synthetic}))
    loci = est.get_loci_df(index).set_index("locus_id")
    in_order = 0.1 + 0.2 + 0.3
    assert in_order != 0.3 + 0.2 + 0.1
    assert loci.loc[0, "count_nascent"] == in_order
    assert loci.loc[1, "count_unambig"] == in_order
    # n_transcripts counts the annotated transcripts alone, n_nascent the synthetic spans
    assert (loci["n_nascent"].tolist(), loci["n_transcripts"].tolist()) == ([3, 0], [0, 3])
