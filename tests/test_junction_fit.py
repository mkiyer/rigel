"""``rigel.junction_fit`` — the library's strand rate, how well it is known, and its junctions' scatter.

The rate is right at every strength, from no strands to perfect ones. One read among many moves it, its error and the
scatter next to nothing, and a gene on the wrong strand takes what its junctions weigh from the others. No junction counts
for more than one, however deep. ``strand_fit_summary`` and ``fit_strand_balance`` carry what the fit reads.
"""

from __future__ import annotations

import numpy as np
import pytest
from scipy.special import betaln

from rigel.calibration.strand_balance import StrandBalance, fit_strand_balance
from rigel.junction_fit import fit_junction_strand, one_rate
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
    """The strand law that calibration reads off such a table."""
    fit = fit_junction_strand(sense, depth)
    return StrandBalance(fit.kappa, int(np.sum(depth)), False, fit.scatter, fit.error)


def _junctions(*kinds):
    """``(sense, depth)`` of the junctions of each kind ``(how many, sense reads, reads)``."""
    many, sense, depth = np.array(kinds).T
    return np.repeat(sense, many), np.repeat(depth, many)


def _depth(rng, n=2_000):
    return np.minimum(rng.lognormal(4.0, 1.8, n).astype(int) + 1, 50_000)


#: The spliced reads that 12 million pairs of captured gDNA without any RNA left at annotated junctions, by junction.
GDNA_JUNCTIONS = np.array([12, 8, 6, 6, 5, 4, 4, 4] + [2] * 7 + [1] * 19)


class TestTheRate:
    @pytest.mark.parametrize("sense", [0.001, 0.02, 0.3, 0.8, 0.9, 0.99])
    def test_it_lies_as_near_the_truth_as_its_error_says(self, sense):
        rng = np.random.default_rng(7)
        depth = _depth(rng, 300)
        fits = [fit_junction_strand(rng.binomial(depth, sense), depth) for _ in range(10)]
        off = np.array([(fit.kappa - sense) / fit.error for fit in fits])
        assert 0.3 < off.std() < 1.7 and abs(off.mean()) < 1.0

    def test_strands_kept_in_three_pairs_of_five_need_more_than_a_small_panel(self):
        """300 junctions that lean so far might do so by chance if the reads of each were copies of one molecule. The rate is
        then read nearer ½, by less than its error. 3,000 junctions show it."""
        rng = np.random.default_rng(7)
        few, many = (
            fit_junction_strand(rng.binomial(depth, 0.6), depth)
            for depth in (_depth(rng, 300), _depth(rng, 3_000))
        )
        assert 0.55 < few.kappa < 0.6 < few.kappa + few.error and few.error < 0.05
        assert many.kappa == pytest.approx(0.6, abs=0.002) and many.error < 0.002

    @pytest.mark.parametrize("sense", [0.01, 0.99, 0.9, 0.7])
    def test_the_rate_of_a_deep_library_is_known_to_the_third_digit(self, sense):
        """Junctions whose own rates differ, as those of a library that keeps its strands do."""
        rng = np.random.default_rng(11)
        depth = _depth(rng, 10_000)
        rate = rng.beta(sense * 500.0, (1.0 - sense) * 500.0, depth.size)
        fit = fit_junction_strand(rng.binomial(depth, rate), depth)
        assert fit.kappa == pytest.approx(sense, abs=0.001) and fit.error < 0.001

    @pytest.mark.parametrize("sense", [0.498, 0.5, 0.505])
    def test_a_slight_lean_is_read_as_no_more_than_that(self, sense):
        rng = np.random.default_rng(7)
        depth = _depth(rng, 300)
        for _ in range(10):
            fit = fit_junction_strand(rng.binomial(depth, sense), depth)
            assert abs(fit.kappa - 0.5) < abs(sense - 0.5) + 4.0 * 0.5 / np.sqrt(depth.sum())

    def test_reads_of_gdna_and_reversed_junctions_hardly_count(self):
        """Real spliced reads of misaligned gDNA, and a few reversed junctions, beside a stranded library's own 5,534
        reads. They move the rate by less than a hundredth, and leave most of what the strands are worth."""
        rng = np.random.default_rng(3)
        depth = np.minimum(rng.lognormal(0.3, 1.0, 2_000).astype(int) + 1, 200)
        sense = rng.binomial(depth, 0.999)
        assert _balance(sense, depth).information > 0.98
        gdna = rng.binomial(GDNA_JUNCTIONS, 0.5)
        for more, reads, kept in (
            (gdna, GDNA_JUNCTIONS, 0.75),
            ([0, 1, 0], [40, 7, 300], 0.97),
            (np.r_[gdna, 0, 1, 0], np.r_[GDNA_JUNCTIONS, 40, 7, 300], 0.75),
        ):
            beside = _balance(np.r_[sense, more], np.r_[depth, reads])
            assert beside.rna_sense_frac > 0.991 and beside.information > kept

    @pytest.mark.parametrize("junctions, least", [(20, 0.5), (100, 0.9)])
    def test_a_small_panel_keeps_its_strands_beside_the_reads_of_gdna(self, junctions, least):
        """Genes with some 1,000 spliced reads at each junction, and as many or more junctions of misaligned gDNA."""
        for draw in range(10):
            rng = np.random.default_rng([junctions, draw])
            depth = np.r_[
                rng.poisson(1_000 * rng.lognormal(-0.5, 1.0, junctions)) + 1, GDNA_JUNCTIONS
            ]
            rate = np.r_[rng.beta(0.6, 299.4, junctions), np.full(GDNA_JUNCTIONS.size, 0.5)]
            law = _balance(rng.binomial(depth, rate), depth)
            assert law.rna_sense_frac < 0.05 and law.information > least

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
        assert kappa[0] == 0.5 and 0.5 < kappa[1] < 0.6 and kappa[3] < 0.71 and kappa[10] > 0.9
        assert np.all(np.diff(kappa) > 0.0) and np.diff(kappa).max() < 0.1 and kappa[-1] > 0.98

    @pytest.mark.parametrize("reads, sense", [(60, 41), (500, 295), (2_000, 1_100), (500, 250)])
    def test_single_reads_are_as_many_independent_ones(self, reads, sense):
        """Junctions of one read each cannot show whether the reads of one are alike, and there is nothing to weigh."""
        fit = fit_junction_strand(np.arange(reads) < sense, np.ones(reads))
        plain = one_rate(sense, reads)
        assert (fit.kappa, fit.error) == pytest.approx((plain.kappa, plain.error), rel=0.01)

    def test_a_deep_junction_does_not_hide_a_thousand_single_ones(self):
        """1,500 junctions of one read each and one of 1,500 reads, all at one rate. Both kinds show it, and one read more at
        one of the many changes next to nothing."""
        sense, depth = _junctions((1_485, 1, 1), (15, 0, 1), (1, 1_485, 1_500))
        whole = _balance(sense, depth)
        assert whole.rna_sense_frac == pytest.approx(0.99, abs=0.002) and whole.information > 0.93
        for law in _one_read_off(sense, depth, 0):
            assert abs(law.information - whole.information) < 0.005

    @pytest.mark.parametrize("sense", [0.6, 0.75, 0.9])
    @pytest.mark.parametrize("more, copies", [(0.0, 20), (0.2, 20), (0.2, 3), (3.0, 5)])
    def test_copies_of_a_few_molecules_are_not_read_as_stronger_strands(self, sense, more, copies):
        """300 junctions that hold the copies of one molecule or a few. Those of a molecule from the other side lie there all
        together, as the reads of a gene that is annotated on the wrong strand do. But there are many of them."""
        for draw in range(5):
            rng = np.random.default_rng([draw, int(100 * sense), copies])
            molecule = np.repeat(np.arange(300), 1 + rng.poisson(more, 300))
            reads = 1 + rng.poisson(rng.exponential(copies, molecule.size))
            side = rng.random(molecule.size) < sense
            law = _balance(np.bincount(molecule, reads * side), np.bincount(molecule, reads))
            assert law.rna_sense_frac < sense + 0.15
            assert law.information < 4.0 * (sense - 0.5) ** 2 + 0.2

    @pytest.mark.parametrize(
        "sense, depth",
        [
            _junctions((10_000, 9, 10), (1, 20_000, 200_000)),
            _junctions((295, 1, 1), (205, 0, 1), (5, 1, 2)),
            _junctions((40, 3, 7), (12, 0, 2), (3, 50, 60)),
            _junctions((1, 1, 3), (1, 2, 4)),
        ],
    )
    def test_either_protocol_is_read_alike(self, sense, depth):
        one, other = (fit_junction_strand(s, depth) for s in (sense, depth - sense))
        assert one.kappa == pytest.approx(1.0 - other.kappa, abs=1e-9)
        assert (one.error, one.scatter) == pytest.approx((other.error, other.scatter), rel=1e-6)

    def test_the_two_strands_shares_add_up_to_the_last_bit(self):
        """Also next to ½, where a share below it could be told apart from ½ and its complement could not."""
        rng = np.random.default_rng(5)
        for n in (1, 3, 10, 10**4, 10**9, 10**15):
            for k in {0, n // 2, n // 2 + 1, *rng.integers(0, n + 1, 20).tolist()}:
                kappa = one_rate(k, n).kappa
                assert kappa + (1.0 - kappa) == 1.0 and 1.0 - (1.0 - kappa) == kappa

    def test_a_table_without_a_read_is_none(self):
        assert fit_junction_strand([], []) == fit_junction_strand([0, 0], [0, 0]) == one_rate(0, 0)


def _one_read_off(sense, depth, at) -> list[StrandBalance]:
    """The laws of the tables with one read more or one less at junction ``at``, on either side, or with one more at a
    junction of its own (``at = None``)."""
    laws = []
    for side in (0, 1):
        if at is None:
            laws.append(_balance(np.append(sense, side), np.append(depth, 1)))
            continue
        for by in (1, -1):
            k, n = sense.copy(), depth.copy()
            k[at], n[at] = k[at] + by * side, n[at] + by
            if 0 <= k[at] <= n[at]:
                laws.append(_balance(k[n > 0], n[n > 0]))
    return laws


class TestNoReadDecides:
    @pytest.mark.parametrize(
        "kinds",
        [
            [(13, 1_000, 1_000), (1, 0, 1_000)],
            [(13, 300, 300), (1, 0, 300)],
            [(13, 5_000, 5_000), (1, 0, 5_000)],
            [(30, 1_000, 1_000), (1, 0, 1_000)],
            [(12, 0, 1_000), (2, 1_000, 1_000)],
            [(7, 1_000, 1_000), (7, 0, 1_000)],
            [(8, 99, 100), (1, 0, 2_000)],
            [(2, 990, 1_000)],
            [(1, 990, 1_000)],
            [(1, 5_000, 5_000), (30, 1, 1)],
            [(5_000, 9, 10), (4_000, 1, 1), (1_000, 0, 1)],
            [(1_000, 18, 20), (1_171, 1, 1), (1_171, 0, 1)],
            [(336, 1, 2), (300, 0, 100)],
        ],
    )
    def test_one_among_thousands_moves_next_to_nothing(self, kinds):
        """At a new junction or at an old one, on either side, one more or one less. Also where every junction lies wholly on
        one side or the other: a single read there is the first to show that the reads of a junction are not all copies. And
        where shallow junctions and deep ones show two different things of that."""
        sense, depth = _junctions(*kinds)
        whole = _balance(sense, depth)
        for at in [None, *np.unique(np.stack([sense, depth]), axis=1, return_index=True)[1]]:
            for law in _one_read_off(sense, depth, at):
                assert abs(law.rna_sense_frac - whole.rna_sense_frac) < 0.015
                assert abs(law.spread - whole.spread) < 0.015
                assert abs(law.information - whole.information) < 0.02

    @pytest.mark.parametrize("junctions, depth, sense", [(14, 1_000, 1_000), (40, 100, 99)])
    def test_the_strands_fade_by_degrees_with_single_reads_on_the_other_side(
        self, junctions, depth, sense
    ):
        """Up to 200 of them beside a small panel, each at a junction of its own."""
        laws = [
            _balance(*_junctions((junctions, sense, depth), (more, 0, 1))) for more in range(0, 201)
        ]
        kept = np.array([law.information for law in laws])
        rate = np.array([law.rna_sense_frac for law in laws])
        assert kept[-1] < 0.5 * kept[0] and np.abs(np.diff(kept)).max() < 0.03
        assert np.all(np.diff(rate) < 0.0) and np.diff(rate).min() > -0.015

    def test_nor_does_it_in_tables_of_every_make_up(self):
        """Up to 40 junctions of any depth, rate and scatter, a few of them reversed, beside single reads: 120 tables that
        hold 5,000 reads or more, a read more or less in 20 places."""
        moved = []
        for draw in range(400):
            rng = np.random.default_rng([91, draw])
            n = rng.integers(1, 40)
            depth = np.maximum(
                rng.poisson(10 ** rng.uniform(0.5, 3.5) * rng.lognormal(0.0, 1.0, n)), 1
            )
            alike, sense = rng.choice([0.003, 0.03, 0.3, 0.9]), rng.choice([0.001, 0.01, 0.1, 0.4])
            size = 1.0 / alike - 1.0
            rate = rng.beta(sense * size, (1.0 - sense) * size, n)
            rate[: rng.integers(0, 3)] = 1.0 - sense
            depth = np.r_[depth, np.ones(rng.integers(0, 60), int)]
            rate = np.r_[rate, np.full(depth.size - n, 0.5)]
            if depth.sum() < 5_000:
                continue
            counts = rng.binomial(depth, rate)
            whole = _balance(counts, depth)
            for at in [None, *rng.integers(0, depth.size, 5)]:
                for law in _one_read_off(counts, depth, at):
                    off = law.rna_sense_frac - whole.rna_sense_frac
                    moved.append((abs(off), abs(law.information - whole.information)))
        rate, information = np.array(moved).T
        assert rate.size > 2_000
        assert rate.max() < 0.02 and np.quantile(rate, 0.99) < 0.006
        assert information.max() < 0.12 and np.quantile(information, 0.99) < 0.04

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
        """The copies make its junctions scatter, and what one junction's reads show together is not read as that many."""
        rng = np.random.default_rng(421)
        for _ in range(40):
            law = _balance(*self._drawn_again(rng))
            assert law.information < 0.002 and abs(law.rna_sense_frac - 0.5) < 0.05


class TestAGeneOnTheWrongStrand:
    @pytest.mark.parametrize("own, kept", [(0.0, 0.9), (0.5, 0.75)])
    @pytest.mark.parametrize("junctions", [1, 12])
    def test_a_gene_on_the_other_strand_leaves_the_others_theirs(self, own, kept, junctions):
        """A gene of one junction or a dozen, as deep as the deepest of 1,000 others, that lies wholly on the other strand, as
        one annotated on the wrong strand does, or on both alike, as the DNA of a construct without introns would."""
        rng = np.random.default_rng([12, junctions])
        depth = np.minimum(rng.lognormal(4.0, 1.5, 1_000).astype(int) + 1, 20_000)
        counts = rng.binomial(depth, rng.beta(0.5, 499.5, depth.size))
        gene = np.sort(depth)[-junctions:]
        alone = _balance(counts, depth)
        beside = _balance(np.r_[counts, ((1.0 - own) * gene).astype(int)], np.r_[depth, gene])
        assert alone.information > 0.98
        assert beside.rna_sense_frac < 0.01 and beside.information > kept

    @pytest.mark.parametrize("depth", [30, 1_000])
    def test_a_gene_counts_by_its_junctions(self, depth):
        """Beside 5,000 junctions of 30 reads that agree it takes the more the more of all that they count for it holds. With
        half of it nothing is left, and with more it turns the side."""

        def beside(junctions):
            weight = np.repeat([30.0, depth], [5_000, junctions])
            weight /= weight + weight.mean()
            law = _balance(*_junctions((5_000, 30, 30), (junctions, 0, depth)))
            return weight[5_000:].sum() / weight.sum(), law

        many = np.unique(np.geomspace(1, 12_000 if depth == 30 else 1_600, 40).astype(int))
        part, laws = zip(*(beside(junctions) for junctions in many))
        part, kept = np.array(part), np.array([law.information for law in laws])
        for held, left in (
            (0.01, 0.99),
            (0.027, 0.956),
            (0.1, 0.69),
            (0.2, 0.30),
            (0.3, 0.08),
            (0.5, 0.0),
        ):
            assert np.interp(held, part, kept) == pytest.approx(left, abs=0.02)
        assert part[-1] > 0.7 and laws[-1].rna_sense_frac < 0.3
        assert np.all(np.diff(kept[part < 0.5]) < 0.0)

    @pytest.mark.parametrize("sense", [0.9, 0.75, 0.1])
    @pytest.mark.parametrize("deep, off", [(100, 0.005), (100_000, 0.01), (10_000_000, 0.02)])
    def test_a_deep_reversed_junction_sets_no_rate(self, sense, deep, off):
        """It may hold most of the spliced reads. 5,000 others agree. The deeper it is, the less the others count, as a
        junction's depth on average goes with it."""
        rng = np.random.default_rng(7)
        depth = np.append(np.full(5_000, 20), deep)
        n_sense = rng.binomial(depth, np.append(np.full(5_000, sense), 1.0 - sense))
        law = _balance(n_sense, depth)
        assert law.rna_sense_frac == pytest.approx(sense, abs=off)
        assert law.information > 0.8 * 4.0 * (sense - 0.5) ** 2

    def test_in_a_small_panel_one_that_disagrees_counts_by_degrees(self):
        """Each of 20 junctions has 99 of 100 reads on one side, and one has none of its own there. With every read of it the
        strands count for less, a little at a time. As deep as the others it leaves two thirds of what they are worth, and
        with 20 times their depth a third."""
        kept, rate = [], []
        for depth in [*range(40), 60, 100, 300, 1_000, 2_000]:
            law = _balance(*_junctions((20, 99, 100), (1, 0, depth)))
            kept.append(law.information)
            rate.append(law.rna_sense_frac)
        assert np.all(np.diff(kept[1:]) < 1e-3) and np.all(np.diff(rate[1:]) < 1e-3)
        assert np.abs(np.diff(kept[:40])).max() < 0.03
        assert kept[0] > 0.9 and kept[41] > 0.6 and kept[-1] > 0.3 and rate[-1] > 0.9

    @pytest.mark.parametrize("depth", [10, 1_000, 100_000])
    def test_a_few_that_agree_do_not_show_that_strands_are_kept(self, depth):
        """All the reads of a junction may be copies of one molecule, which lies on one side in any library. So three
        junctions that agree show no more than three reads would, however many they hold, and ten show it nearly."""
        kept = [
            _balance(*_junctions((junctions, depth, depth))).information
            for junctions in (1, 2, 3, 5, 10, 30)
        ]
        assert np.all(np.diff(kept) > -1e-12)
        assert kept[2] < 0.05 and kept[3] < 0.3 and 0.7 < kept[4] < 0.8 and kept[5] > 0.9

    @pytest.mark.parametrize("many", [10, 1_000])
    def test_as_many_on_either_side_are_no_protocol(self, many):
        """However well each junction's own reads agree. Where one half of them is twice as deep, more is known of its rate,
        and the rate leans to it a little."""
        law = _balance(*_junctions((many, 9, 10), (many, 1, 10)))
        assert law.rna_sense_frac == pytest.approx(0.5, abs=1e-12) and law.information == 0.0
        assert _balance(*_junctions((many, 9, 10), (many, 2, 20))).information < 0.05


class TestScatter:
    """How far one junction's own strand rate lies from the library's."""

    @pytest.mark.parametrize("size", [50.0, 400.0])
    @pytest.mark.parametrize("sense_first", [True, False])
    def test_rates_that_vary_are_read_at_their_own_spread(self, size, sense_first):
        """Junctions whose wrong-strand rate is drawn from a Beta law read that law's standard deviation, the same for
        either protocol."""
        rng = np.random.default_rng(3)
        depth, error = _depth(rng, 8_000), 2e-3
        wrong = rng.binomial(depth, rng.beta(error * size, (1.0 - error) * size, depth.size))
        fit = fit_junction_strand(depth - wrong if sense_first else wrong, depth)
        assert fit.scatter == pytest.approx(np.sqrt(error * (1.0 - error) / (size + 1.0)), rel=0.15)

    @pytest.mark.parametrize("error", [1e-4, 2e-3, 0.05])
    def test_junctions_at_one_rate_have_next_to_no_scatter(self, error):
        """Chance alone hardly reads as scatter: on six draws at one rate it is less than what the counts of a junction of a
        thousand reads leave open of its rate."""
        rng = np.random.default_rng(5)
        depth = _depth(rng)
        for _ in range(6):
            wrong = rng.binomial(depth, error)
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
        assert one.scatter < 0.1 * spread and many.scatter == pytest.approx(spread, rel=0.1)
        assert many.kappa == pytest.approx(sense, abs=5.0 * spread / np.sqrt(depth.size))

    @pytest.mark.parametrize(
        "kinds",
        [
            [(3, 1, 1)],
            [(20, 99, 100), (1, 0, 40)],
            [(40, 1, 7), (12, 0, 2), (3, 50, 60)],
            [(200, 199, 200), (30, 5, 10)],
        ],
    )
    def test_it_is_the_mean_over_every_worth_of_a_junction(self, kinds):
        """Summed outright over 2,000 worths ``w`` from two reads to all of the library's, each as likely beforehand as
        another, at the likeliest rate of each: the reads of a junction are alike by ``1/w``, whichever way round it lies."""
        many, k, n = np.array(kinds, float).T
        weight = many * n / (n + (many @ n) / many.sum())
        size = np.linspace(1.0, many @ n + 1.0, 2_000)[:, None, None]
        rate = 1.0 / (1.0 + np.exp(np.linspace(0.0, 12.0, 241)))[:, None]
        a, b = rate * size, (1.0 - rate) * size
        either = np.logaddexp(betaln(k + a, n - k + b), betaln(n - k + a, k + b)) - betaln(a, b)
        held = np.max(either @ weight, axis=1)
        held = np.exp(held - held.max())
        alike = (held / (1.0 + size[:, 0, 0])).sum() / held.sum()
        fit = fit_junction_strand(*_junctions(*kinds))
        assert fit.scatter == pytest.approx(
            np.sqrt(alike * fit.kappa * (1.0 - fit.kappa)), rel=0.05
        )

    @pytest.mark.parametrize(
        "kinds, kappa, scatter",
        [
            ([(336, 1, 2), (300, 0, 100)], 0.191935094, 0.277522059),
            ([(3_933, 1, 2), (1_061, 0, 6_518)], 0.351340419, 0.337527824),
            ([(62, 3, 6), (7_166, 0, 499)], 0.000971905, 0.011049495),
            ([(4_192, 1, 7), (17_472, 0, 25), (8_045, 52, 296)], 0.133654523, 0.000289327),
        ],
    )
    def test_two_answers_count_for_what_each_holds(self, kinds, kappa, scatter):
        """Shallow junctions lie on both sides and deep ones on one. So the reads of a junction may be nearly independent or
        nearly alike, and the likelihood has a peak for either: one at an end of its range, or one of a hundredth of it, and
        next to nothing between them. The numbers are sums over a million worths, and those of a range that was divided
        until they changed no more."""
        fit = fit_junction_strand(*_junctions(*kinds))
        assert (fit.kappa, fit.scatter) == pytest.approx((kappa, scatter), abs=1e-6)

    def test_the_nodes_hold_the_likelihood_of_many_junctions(self):
        """With 236,000 of them it is steep, and here its two peaks hold the same to a single junction. Too few nodes would
        misjudge by nats which holds more."""
        fit = fit_junction_strand(*_junctions((195_339, 8, 20), (40_794, 198, 1_975)))
        assert fit.kappa == pytest.approx(0.188026, abs=2e-3)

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
