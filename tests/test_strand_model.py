"""`rigel.strand_model` — the 2x2 sense/antisense counts, the per-sj table underneath them, and the
posterior they imply.

The counts and their accumulation; the per-sj strand table, which is what the junction fit behind κ
reads and which the 2x2 is only the marginal of; the posterior over a fragment's strand; the derived
properties; the container that holds one model per population; and the scanner's own count of the
all-exonic diagnostic's 2x2, against a recount of the same fragments. A model that kept only the 2x2
would satisfy every marginal check and silently fall back to the pooled κ, splice artifacts and all.
"""

import numpy as np
import pytest
from scipy.special import betaln, expit

from rigel.types import Strand
from rigel.strand_model import SJStrandTable, StrandModel, StrandModels

#: ``(alignment strand, reference strand)`` → the ``StrandModel`` cell that counts it.
_CELLS = {
    (Strand.POS, Strand.POS): "pos_pos",
    (Strand.POS, Strand.NEG): "pos_neg",
    (Strand.NEG, Strand.POS): "neg_pos",
    (Strand.NEG, Strand.NEG): "neg_neg",
}


def _counts(pairs) -> dict[str, int]:
    """File ``[(align, reference, count), ...]`` into the four cells of the 2x2."""
    counts = dict.fromkeys(_CELLS.values(), 0)
    for a, s, n in pairs:
        counts[_CELLS[(a, s)]] += n
    return counts


def _model(pairs) -> StrandModel:
    return StrandModel(**_counts(pairs))


def _contingency(model: StrandModel) -> tuple[int, int, int, int]:
    """The model's 2×2, in the order ``SJStrandTable.contingency`` returns it."""
    return (model.pos_pos, model.pos_neg, model.neg_pos, model.neg_neg)


def _table(rows) -> SJStrandTable:
    """Build a table from ``[(motif_strand, n_sense, n_antisense), ...]``."""
    motif = [int(m) for m, _, _ in rows]
    return SJStrandTable(
        ref_id=np.zeros(len(rows), dtype=np.int32),
        start=np.arange(len(rows), dtype=np.int64) * 1000,
        end=np.arange(len(rows), dtype=np.int64) * 1000 + 100,
        motif_strand=np.asarray(motif, dtype=np.int8),
        n_sense=np.asarray([s for _, s, _ in rows], dtype=np.int64),
        n_antisense=np.asarray([a for _, _, a in rows], dtype=np.int64),
    )


class TestStrandModelCounts:
    """The 2×2 contingency table and derived counts."""

    def test_default_counts_are_zero(self):
        sm = StrandModel()
        assert sm.pos_pos == 0
        assert sm.pos_neg == 0
        assert sm.neg_pos == 0
        assert sm.neg_neg == 0
        assert sm.n_observations == 0
        assert sm.sj_table is None

    def test_same_and_opposite_are_the_diagonals(self):
        sm = _model(
            [
                (Strand.POS, Strand.POS, 3),
                (Strand.POS, Strand.NEG, 5),
                (Strand.NEG, Strand.POS, 7),
                (Strand.NEG, Strand.NEG, 11),
            ]
        )
        assert (sm.pos_pos, sm.pos_neg, sm.neg_pos, sm.neg_neg) == (3, 5, 7, 11)
        assert sm.n_same == 3 + 11
        assert sm.n_opposite == 5 + 7
        assert sm.n_observations == 26

    def test_is_immutable(self):
        sm = _model([(Strand.POS, Strand.POS, 1)])
        with pytest.raises(Exception):
            sm.pos_pos = 99


class TestSJStrandTable:
    """The per-sj refinement and the marginal identity that licenses it."""

    def test_empty(self):
        t = SJStrandTable.empty()
        assert t.n_sj == 0
        assert t.n_observations == 0
        assert t.contingency() == (0, 0, 0, 0)

    def test_marginal_is_the_2x2(self):
        """The correctness argument: the 2x2 is exactly the table's marginal."""
        t = _table([(Strand.POS, 3, 7), (Strand.POS, 10, 2), (Strand.NEG, 5, 4)])
        pos_pos, pos_neg, neg_pos, neg_neg = t.contingency()
        assert pos_pos == 3 + 10  # sense on motif-POS sj
        assert neg_pos == 7 + 2  # antisense on motif-POS sj
        assert neg_neg == 5  # sense on motif-NEG sj
        assert pos_neg == 4  # antisense on motif-NEG sj

    def test_from_sj_table_agrees_with_the_counted_cells(self):
        """One population, two routes: the table's marginal and the same fragments filed cell by cell give the
        same 2×2."""
        rows = [(Strand.POS, 3, 7), (Strand.POS, 10, 2), (Strand.NEG, 5, 4)]
        from_table = StrandModel.from_sj_table(_table(rows))
        # The same fragments, each in its cell: motif POS + sense ⇒ (align POS, sj POS), etc.
        from_cells = _model(
            [
                (Strand.POS, Strand.POS, 13),  # sense on motif POS
                (Strand.NEG, Strand.POS, 9),  # antisense on motif POS
                (Strand.NEG, Strand.NEG, 5),  # sense on motif NEG
                (Strand.POS, Strand.NEG, 4),  # antisense on motif NEG
            ]
        )
        assert (from_table.pos_pos, from_table.pos_neg, from_table.neg_pos, from_table.neg_neg) == (
            from_cells.pos_pos,
            from_cells.pos_neg,
            from_cells.neg_pos,
            from_cells.neg_neg,
        )

    def test_depth_and_totals(self):
        t = _table([(Strand.POS, 3, 7), (Strand.NEG, 100, 0)])
        np.testing.assert_array_equal(t.depth, [10, 100])
        assert t.n_observations == 110
        assert t.n_sj == 2
        m = StrandModel.from_sj_table(t)
        assert m.n_same / m.n_observations == pytest.approx(
            103 / 110
        )  # the marginal; κ is TestTheRateFromTheJunctions's

    def test_to_dict_reports_the_sj_evidence(self):
        t = _table([(Strand.POS, 1, 1), (Strand.POS, 60, 60), (Strand.NEG, 900, 200)])
        d = t.to_dict()
        assert set(d) == {
            "n_sj",
            "n_observations",
            "depth_median",
            "depth_p90",
            "depth_p99",
            "depth_max",
        }
        assert d["n_sj"] == 3
        assert d["n_observations"] == 2 + 120 + 1100
        assert d["depth_max"] == 1100

    def test_model_carries_table_through(self):
        t = _table([(Strand.POS, 4, 1)])
        sm = StrandModel.from_sj_table(t)
        assert sm.sj_table is t
        assert sm.n_observations == 5


class TestStrandModelPosterior:
    """The posterior mean of the rate over two answers at even odds: the library keeps no strand, and the rate is ½, or it
    keeps them, and the rate is anything from 0 to 1."""

    @staticmethod
    def _mean(n_same, n_opposite):
        n = n_same + n_opposite
        log_odds = n * np.log(2.0) + betaln(n_same + 1.0, n_opposite + 1.0)
        return 0.5 + expit(log_odds) * ((n_same + 1.0) / (n + 2.0) - 0.5)

    def test_no_observations(self):
        assert StrandModel().p_r1_sense == 0.5

    @pytest.mark.parametrize(
        "n_same, n_opposite", [(1, 0), (0, 1), (3, 0), (0, 40), (7, 2), (10**6, 0)]
    )
    def test_the_rate_is_the_posterior_mean(self, n_same, n_opposite):
        """The rate is never 0 and never 1, however many fragments agree, and the rate of the other protocol is its
        complement."""
        sm = _model([(Strand.POS, Strand.POS, n_same), (Strand.NEG, Strand.POS, n_opposite)])
        assert sm.p_r1_sense == pytest.approx(self._mean(n_same, n_opposite), rel=1e-12)
        assert 0.0 < sm.p_r1_sense < 1.0 and 0.0 < sm.p_r1_antisense < 1.0
        other = _model([(Strand.NEG, Strand.POS, n_same), (Strand.POS, Strand.POS, n_opposite)])
        assert other.p_r1_sense == pytest.approx(sm.p_r1_antisense, rel=1e-12)

    def test_strong_fr_library(self):
        """A strongly R1-sense library (most same-direction)."""
        sm = _model([(Strand.POS, Strand.POS, 95), (Strand.POS, Strand.NEG, 5)])
        assert sm.p_r1_sense == pytest.approx(96 / 102)
        assert sm.strand_specificity > 0.9
        assert sm.read1_sense is True

    def test_strong_rf_library(self):
        """A strongly R1-antisense library (most opposite-direction)."""
        sm = _model([(Strand.POS, Strand.POS, 5), (Strand.POS, Strand.NEG, 95)])
        assert sm.p_r1_sense < 0.1
        assert sm.p_r1_antisense > 0.9
        assert sm.strand_specificity > 0.9
        assert sm.read1_sense is False


class TestStrandModelProperties:
    def test_posterior_variance_with_data(self):
        sm = _model([(Strand.POS, Strand.POS, 80), (Strand.POS, Strand.NEG, 20)])
        # Beta(81, 21), for 80 of 100 on one strand leave next to no chance that the library keeps none
        assert sm.posterior_variance() == pytest.approx(81 * 21 / 102**2 / 103, rel=1e-5)

    def test_posterior_variance_no_observations(self):
        # ½, or anything from 0 to 1, one as likely as the other
        assert StrandModel().posterior_variance() == pytest.approx(0.5 / 12.0)

    def test_wald_interval_95(self):
        sm = _model([(Strand.POS, Strand.POS, 95), (Strand.POS, Strand.NEG, 5)])
        lo, hi = sm.wald_interval_95()
        assert lo < hi
        assert lo > 0.88  # should be heavily skewed towards 1.0
        assert hi <= 1.0


class TestStrandModelsContainer:
    """The StrandModels container and its construction from a scanner dict."""

    def _scan_dict(self, rows, exonic=()):
        t = _table(rows)
        return {
            "sj_ref_id": t.ref_id,
            "sj_start": t.start,
            "sj_end": t.end,
            "sj_motif_strand": t.motif_strand,
            "sj_n_sense": t.n_sense,
            "sj_n_antisense": t.n_antisense,
            **{f"exonic_{cell}": n for cell, n in _counts(exonic).items()},
        }

    def test_delegation_to_exonic_spliced(self):
        models = StrandModels.from_scan(self._scan_dict([(Strand.POS, 50, 0)]))
        assert models.strand_specificity == models.exonic_spliced.strand_specificity
        assert models.p_r1_sense == models.exonic_spliced.p_r1_sense
        assert models.read1_sense == models.exonic_spliced.read1_sense
        assert models.n_observations == models.exonic_spliced.n_observations

    def test_the_rate_from_a_scan(self):
        """Ten reads that agree show a protocol where ten junctions hold them. At one junction they may be copies."""
        ten, one = (
            StrandModels.from_scan(self._scan_dict(rows)).p_r1_sense
            for rows in ([(Strand.POS, 1, 0)] * 10, [(Strand.POS, 10, 0)])
        )
        assert ten == pytest.approx(TestStrandModelPosterior._mean(10, 0), abs=2e-3)
        assert 0.6 < one < 0.75

    def test_spliced_2x2_is_the_table_marginal(self):
        """The container's spliced model has one source of truth: the sj table."""
        rows = [(Strand.POS, 30, 3), (Strand.NEG, 12, 5)]
        models = StrandModels.from_scan(self._scan_dict(rows))
        assert _contingency(models.exonic_spliced) == models.sj_table.contingency()
        assert models.sj_table.n_sj == 2

    def test_zero_observations_warns(self, caplog):
        models = StrandModels.from_scan(self._scan_dict([]))
        with caplog.at_level("WARNING"):
            models.warn_if_underpowered()
        assert "No spliced strand observations" in caplog.text
        assert models.p_r1_sense == 0.5

    def test_low_observations_warns(self, caplog):
        models = StrandModels.from_scan(self._scan_dict([(Strand.POS, 5, 0)]))
        with caplog.at_level("WARNING"):
            models.warn_if_underpowered()
        assert "Only 5 spliced strand observations" in caplog.text

    def test_diagnostic_model_built_from_its_counts_and_has_no_table(self):
        """Each of the scanner's four counts lands in its own cell: distinct counts, so a swap shows."""
        exonic = [
            (Strand.POS, Strand.POS, 3),
            (Strand.POS, Strand.NEG, 5),
            (Strand.NEG, Strand.POS, 7),
            (Strand.NEG, Strand.NEG, 11),
        ]
        models = StrandModels.from_scan(self._scan_dict([(Strand.POS, 1, 0)], exonic=exonic))
        m = models.exonic
        assert (m.pos_pos, m.pos_neg, m.neg_pos, m.neg_neg) == (3, 5, 7, 11)
        assert m.n_observations == 26
        assert m.sj_table is None

    def test_default_container_has_an_empty_table(self):
        assert StrandModels().sj_table.n_sj == 0


class TestTheScannersExonicCounts:
    """The scanner counts the all-exonic diagnostic's 2x2 itself, so its cells are checked against an
    independent recount of the same fragments from the scan's own buffer: unique mappers whose candidates
    share one strand, filed by alignment strand and the first candidate's strand."""

    def test_each_fragment_is_counted_in_its_cell(self, tmp_path):
        from rigel.config import BamScanConfig
        from rigel.pipeline import scan_and_buffer
        from rigel.sim import ReadSimConfig, Scenario

        # Two genes on opposite strands, imperfectly stranded, so every cell holds fragments.
        sc = Scenario("exonic_2x2", genome_length=5000, seed=11, work_dir=tmp_path / "exonic_2x2")
        sc.add_gene(
            "g1",
            "+",
            [{"t_id": "t1", "exons": [(200, 400), (600, 800)], "abundance": 80}],
        )
        sc.add_gene(
            "g2",
            "-",
            [{"t_id": "t2", "exons": [(2500, 2700), (3000, 3200)], "abundance": 30}],
        )
        sim = ReadSimConfig(
            frag_mean=200,
            frag_std=30,
            frag_min=80,
            frag_max=450,
            read_length=100,
            strand_specificity=0.8,
            seed=11,
        )
        result = sc.build_oracle(n_fragments=400, sim_config=sim)
        expect = dict.fromkeys(_CELLS.values(), 0)
        try:
            _stats, models, buffer, _payload = scan_and_buffer(
                str(result.bam_path), result.index, BamScanConfig(sj_strand_tag="XS")
            )
            t_strand = np.asarray(result.index.t_to_strand_arr)
            with buffer:
                for chunk in buffer.iter_chunks_consuming():
                    first, end = chunk.t_offsets[:-1], chunk.t_offsets[1:]
                    keep = (chunk.num_hits == 1) & (chunk.ambig_strand == 0) & (end > first)
                    align = chunk.align_strand[keep]
                    ref = t_strand[chunk.t_indices[first[keep]]]
                    for (a, s), cell in _CELLS.items():
                        expect[cell] += int(np.count_nonzero((align == int(a)) & (ref == int(s))))
        finally:
            sc.cleanup()
        assert min(expect.values()) > 0, "every cell must hold fragments for the check to bite"
        m = models.exonic
        assert (m.pos_pos, m.pos_neg, m.neg_pos, m.neg_neg) == (
            expect["pos_pos"],
            expect["pos_neg"],
            expect["neg_pos"],
            expect["neg_neg"],
        )


@pytest.mark.parametrize("strand", ["+", "-"])
def test_a_fragment_counts_at_the_first_junction_that_was_transcribed(tmp_path, strand):
    """A read across two junctions is one observation of the library's strand. It counts at the first of them in the
    direction of transcription, the right one of a gene on the minus strand, so that the table of a genome read from its
    other end is the same."""
    from _bam_builder import R1_FWD, R2_REV, record, write_bam
    from _index_builder import build_index

    from rigel.config import BamScanConfig
    from rigel.pipeline import scan_and_buffer

    exons = [(1000, 1100), (1200, 1260), (1400, 1700)]
    gtf = "".join(
        f'chr1\tt\texon\t{s + 1}\t{e}\t.\t{strand}\t.\tgene_id "g"; transcript_id "t";\n'
        for s, e in exons
    )
    index = build_index(tmp_path, gtf, {"chr1": 5000})
    records = [
        record("q", R1_FWD, 1070, "30M100N60M140N10M", 1500, xs=strand),
        record("q", R2_REV, 1500, "100M", 1070, xs=strand),
    ]
    bam = write_bam(tmp_path / "q.bam", records, {"chr1": 5000})
    _stats, strands, buffer, _payload = scan_and_buffer(bam, index, BamScanConfig(total_threads=1))
    buffer.cleanup()
    table = strands.exonic_spliced.sj_table
    assert [(int(a), int(b)) for a, b in zip(table.start, table.end)] == [
        (1100, 1200) if strand == "+" else (1260, 1400)
    ]
    assert int(table.n_sense.sum() + table.n_antisense.sum()) == 1


class TestTheRateFromTheJunctions:
    """κ where the model holds a table of junctions. Each counts by what its reads are worth, those of misaligned gDNA and the
    reversed ones hardly count, and the 2×2 stays the record of every read. Where all junctions are alike it is
    ``(n_same + 1)/(n_obs + 2)``, and where they show no strands one half."""

    def test_junctions_of_gdna_and_reversed_ones_do_not_move_it(self):
        from rigel.calibration.strand_balance import fit_strand_balance

        kept = [(Strand.POS, 1, 99)] * 200  # deep, at a rate of 0.01
        gdna = [(Strand.POS, 1, 1)] * 20 + [(Strand.POS, 2, 1)] * 5 + [(Strand.POS, 1, 2)] * 5
        reversed_ = [(Strand.POS, 20, 0)] * 10  # every read on the motif-opposite side
        table = _table(kept + gdna + reversed_)
        model = StrandModel.from_sj_table(table)
        assert model.n_same / model.n_observations > 0.02
        kappa = fit_strand_balance(StrandModels(exonic_spliced=model)).rna_sense_frac
        assert kappa == pytest.approx(0.01, abs=0.001)
        assert model.p_r1_sense == kappa  # the EM reads the same κ
        assert _contingency(model) == table.contingency()

    @pytest.mark.parametrize(
        "rows",
        [
            [(Strand.POS, 3, 297)] * 40 + [(Strand.NEG, 2, 198)] * 30,
            [(Strand.POS, 10, 990)] * 1000,
        ],
        ids=["18-thousand-reads", "a-million"],
    )
    def test_where_all_junctions_are_alike_it_is_the_reads_posterior_mean(self, rows):
        model = StrandModel.from_sj_table(_table(rows))
        expect = (model.n_same + 1.0) / (model.n_observations + 2.0)
        assert model.p_r1_sense == pytest.approx(expect, rel=2e-3)

    @pytest.mark.parametrize(
        "rows",
        [
            [(Strand.POS, 1, 0)],
            [(Strand.POS, 0, 1)],
            [(Strand.NEG, 1, 0)] * 3 + [(Strand.NEG, 0, 1)],
            [(Strand.POS, 2, 0), (Strand.NEG, 1, 2)],
            [(Strand.POS, 1, 0)] * 25 + [(Strand.POS, 0, 1)] * 19,
        ],
        ids=["one-read", "one-read-reversed", "three-of-four", "three-of-five", "44-reads"],
    )
    def test_reads_that_teach_no_strand_leave_every_reader_near_one_half(self, rows):
        """A handful of spliced reads leans by chance: one read is all sense or all antisense. Calibration then takes
        nothing from the strands, and the EM's scorer and the drain, which read ``p_r1_sense``, may not take the lean for a
        protocol: at one read they would hold every fragment on the other strand impossible for RNA."""
        from rigel.calibration.strand_balance import fit_strand_balance

        models = StrandModels(exonic_spliced=StrandModel.from_sj_table(_table(rows)))
        assert models.exonic_spliced.n_same != models.exonic_spliced.n_opposite
        balance = fit_strand_balance(models)
        assert not balance.live and balance.channel_kappa == 0.5
        assert models.p_r1_sense == 1.0 - models.exonic_spliced.p_r1_antisense
        assert models.p_r1_sense == balance.rna_sense_frac == pytest.approx(0.5, abs=0.1)

    def test_an_unstranded_library_reads_one_half(self):
        """Though the reads of most of its junctions all lie on one side: as many junctions lie on the other."""
        model = StrandModel.from_sj_table(
            _table(
                [(Strand.POS, 3, 0)] * 40
                + [(Strand.POS, 0, 3)] * 40
                + [(Strand.POS, 1, 1)] * 100
                + [(Strand.POS, 1, 0)] * 200
                + [(Strand.POS, 0, 1)] * 200
            )
        )
        assert model.p_r1_sense == pytest.approx(0.5, abs=1e-9)
        assert model.n_same == 0.5 * model.n_observations
