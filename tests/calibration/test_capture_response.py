"""``fit_capture_response``: whether the library was captured and how its RNA was, read where two neighbouring junctions
belong to exactly the same transcripts.

The annotation here is drawn at random, exons on a grid of slots, so that junctions share all, some or none of their
transcripts. The pairs, their prices and their conserved shares are worked out from the annotation's coordinates alone.
What the pairs make of RNA that was left alone, captured as gDNA was or captured in part is summed over a fine
lattice of the share, of the readings' errors and of the unevenness with scipy's own law of the counts: that is the
reference the fit is held to. The planted libraries draw every junction's fragments with counting noise and with an
unevenness from place to place. What follows from the response, the efficiencies that gDNA and RNA are captured with
(``captured_as_gdna``, ``captured_as_rna``), closes the module.
"""

from __future__ import annotations

import dataclasses
import itertools
from dataclasses import dataclass
from functools import cached_property

import numpy as np
import pytest
from _capture_result import PMF, capture_result
from _constants import replaced
from _index_builder import build_test_index
from scipy.special import betaln, expit, log_expit, logit, logsumexp
from scipy.stats import betabinom

import rigel.calibration.capture_eff_length as CEL
from rigel.calibration.capture_eff_length import (
    CaptureResponse,
    captured_as_gdna,
    captured_as_rna,
    fit_capture_response,
)
from rigel.calibration.region_arrays import RegionArrays, boundary_region_indices
from rigel.calibration.splice_graph import SpliceJunctionGeometry, build_sj_geometry_arrays
from rigel.config import CONSTANTS
from rigel.calibration.numeric import unit_leggauss
from rigel.native import mixed_log_likelihood, split_log_likelihood

#: Exons and introns are longer than the longest fragment (300 bases), so every transcript has ``E[w] − 1`` starts at
#: each of its junctions and no placement reaches a second one.
EXON, PITCH, GENE = 400, 1000, 9000
#: The saturated level of the stated readings. A junction is priced no higher, unless an object beside it reads higher.
CAP = 50.0
#: The part of the sets where the readings are right, of which nothing is known but that its density is ``2r``: its mean.
RIGHT = 2.0 / 3.0
#: What RNA follows of the differences among captured places where nothing is known, the mean and the standard deviation:
#: none as likely as not, else any part from 0 to 1.
FOLLOWED = 0.25, np.sqrt(1.0 / 6.0 - 0.25**2)
#: The part of the sets whose RNA is then taken as captured as gDNA was, which is as likely as not, and the share of every
#: log that RNA captured in part has: its own has the density ``2b``, and it is none where the readings are errors.
ALIKE, PART = 0.5 * RIGHT, 2.0 / 3.0 * RIGHT
#: The chance that the exons' boundaries are raised at which they are no evidence on capture: a captured library raises
#: both of their kinds, and RNA that the annotation lacks raises either as often as not.
UNINFORMATIVE = 0.5**2


def pulled(log_c: np.ndarray, followed: float = 0.0) -> np.ndarray:
    """The log of RNA's efficiency where gDNA's reads ``log_c`` and RNA follows a part of the differences among captured
    places. Where that is none, a place at 1 and one at the captured level stay. What a place between them lacks of the
    level, as a part of the level's log, is squared, and one above the level comes down to it."""
    lacks = 1.0 - np.minimum(log_c / np.log(CAP), 1.0)
    return followed * log_c + (1.0 - followed) * np.log(CAP) * (1.0 - lacks**2)


@dataclass(frozen=True)
class Library:
    """An annotation of genes whose exons lie in numbered slots: the index, its regions and junctions, and each
    transcript's gene and slots. What else is here is found by coordinates, in the order of the junctions' rows."""

    index: object
    regions: RegionArrays
    junctions: SpliceJunctionGeometry
    #: ``{t_id: (gene, slots)}``
    transcripts: dict

    @cached_property
    def at(self) -> list[tuple[int, int]]:
        """Where each junction's intron starts and ends."""
        start, end, geo = self.regions.start, self.regions.end, self.junctions
        return list(zip(end[geo.src_region].tolist(), start[geo.dst_region].tolist(), strict=True))

    @cached_property
    def users(self) -> list[frozenset]:
        """The transcripts that splice at each junction, from their slots alone."""
        found: dict[tuple[int, int], set] = {}
        for t_id, (gene, slots) in self.transcripts.items():
            for low, high in itertools.pairwise(slots):
                here = GENE * gene + PITCH * low + EXON, GENE * gene + PITCH * high
                found.setdefault(here, set()).add(t_id)
        assert found.keys() == set(self.at) and len(self.at) == len(found)
        return [frozenset(found[here]) for here in self.at]

    @cached_property
    def place(self) -> np.ndarray:
        """How far along its transcripts towards their 3' ends each junction lies, in kilobases, the mean over them: the
        exons before it hold ``EXON`` bases each, and every other gene is read from its other end."""
        found = []
        for (start, _), own in zip(self.at, self.users, strict=True):
            before = [
                EXON * sum(GENE * g + PITCH * s < start for s in slots)
                for g, slots in (self.transcripts[t_id] for t_id in sorted(own))
            ]
            found.append((-1.0) ** (start // GENE) * np.mean(before) / 1000.0)
        return np.array(found)

    @cached_property
    def pairs(self) -> list[tuple[int, int]]:
        """The rows of the junctions that exactly the same transcripts use, two and two along the genome: the first of
        them with the second, the third with the fourth."""
        found = []
        for held in sorted(set(self.users), key=sorted):
            alike = [row for row, own in enumerate(self.users) if own == held]
            alike = sorted(alike, key=self.at.__getitem__)
            found += zip(alike[::2], alike[1::2])
        return found

    def row(self, gene: int, low: int, high: int) -> int:
        """The row of the junction between two slots of a gene."""
        return self.at.index((GENE * gene + PITCH * low + EXON, GENE * gene + PITCH * high))

    def field(self, seed: int, highest: float = 100.0) -> tuple[np.ndarray, np.ndarray]:
        """``(region, boundary)`` efficiencies, each drawn between 1 and ``highest`` on the scale of its log."""
        rng, n = np.random.default_rng(seed), int(self.regions.n_regions)
        return tuple(highest ** rng.random(size) for size in (n, n - 1))

    def towards_the_end(self, fold: float) -> tuple[np.ndarray, np.ndarray]:
        """``(region, boundary)`` efficiencies of junctions alone, 2 at one of a gene and ``fold`` times that at the next
        one towards the 3' end."""
        region, boundary = (np.ones(int(self.regions.n_regions) - k) for k in (0, 1))
        last = {row for pair in self.pairs for row in [max(pair, key=self.place.__getitem__)]}
        for row, (a, b) in enumerate(zip(self.junctions.src_region, self.junctions.dst_region)):
            region[a + 1 : b] = boundary[[a, b - 1]] = 2.0 * (fold if row in last else 1.0)
        return region, boundary

    def price(self, field) -> np.ndarray:
        """What gDNA's readings give every junction, by the rule: the two boundaries less the mean of the intron pieces
        beside them, no lower than the least of the two exon pieces and the two boundaries, and no higher than the best
        of them or than the saturated level."""
        region, boundary = field
        start, end = self.regions.start, self.regions.end
        cut = end[boundary_region_indices(np.asarray(self.regions.ref_id))[0]]
        a, b = np.array(self.at).T
        edges = boundary[np.searchsorted(cut, a)], boundary[np.searchsorted(cut, b)]
        exons = region[np.searchsorted(end, a)], region[np.searchsorted(start, b)]
        introns = region[np.searchsorted(start, a)], region[np.searchsorted(end, b)]
        summed = np.maximum(sum(edges) - 0.5 * sum(introns), np.minimum.reduce([*edges, *exons]))
        return np.minimum(summed, np.maximum(CAP, np.maximum.reduce([*edges, *exons])))

    def draw(self, efficiency, unevenness: float, rng, depth: float = 300.0):
        """Each junction's spliced fragments: its transcripts', each at a rate of its own, times RNA's ``efficiency``
        there, uneven from place to place so that two of them differ by ``unevenness``, and counted."""
        rate = {t_id: depth * np.exp(rng.normal()) for t_id in self.transcripts}
        held = np.array([sum(rate[t_id] for t_id in sorted(own)) for own in self.users])
        uneven = np.exp(unevenness / np.sqrt(2.0) * rng.normal(size=held.size))
        return rng.poisson(held * efficiency * uneven).astype(np.float64)

    def result(self, field, mass, boundaries_raised: float = UNINFORMATIVE, **stated):
        """The calibration result with these efficiencies, these spliced fragments and whatever else is ``stated``."""
        region, boundary = field
        given = dict(boundary=boundary, saturation=CAP, sj_mass=mass) | stated
        given["boundaries_raised"] = boundaries_raised
        return capture_result(self.regions, region, 1e-3, **given)

    def fit(self, field, mass, n_threads: int = 1, **stated):
        result = self.result(field, mass, **stated)
        return fit_capture_response(result, self.index, self.regions, PMF, n_threads)


def _library(tmp_path_factory, genes, name: str) -> Library:
    """``genes``: for each, its transcripts' slots. Every other gene lies on the minus strand."""
    rows, transcripts = [], {}
    for g, isoforms in enumerate(genes):
        for i, slots in enumerate(isoforms):
            t_id = f"g{g}t{i}"
            transcripts[t_id] = g, tuple(slots)
            for a in (GENE * g + PITCH * s for s in slots):
                rows.append(
                    f"chr1\tt\texon\t{a + 1}\t{a + EXON}\t.\t{'+-'[g % 2]}\t.\t"
                    f'gene_id "g{g}"; transcript_id "{t_id}";\n'
                )
    index = build_test_index(tmp_path_factory, "".join(rows), GENE * len(genes) + PITCH, name)
    regions = RegionArrays.from_index(index)
    return Library(index, regions, build_sj_geometry_arrays(index), transcripts)


@pytest.fixture(scope="module")
def paired(tmp_path_factory):
    """200 genes of one transcript of three exons: each gives one pair of junctions, and no two pairs share one."""
    return _library(tmp_path_factory, [[(1, 2, 3)]] * 200, "paired")


@pytest.fixture(scope="module")
def shuffled(tmp_path_factory):
    """Eighty genes of one to six isoforms, each of two to seven exons in slots drawn at random."""
    rng, genes = np.random.default_rng(4), []
    for _ in range(80):
        sizes = rng.integers(2, 8, rng.integers(1, 7))
        drawn = {tuple(sorted((1 + rng.permutation(7)[:n]).tolist())) for n in sizes}
        genes.append(sorted(drawn))
    return _library(tmp_path_factory, genes, "shuffled")


@pytest.fixture(scope="module")
def mixed(tmp_path_factory):
    """Sixty genes of one transcript of four exons. In twenty more a second transcript ends before the last exon, so
    their last junction has one user less than the two before it. In twenty more the second transcript begins in the
    exon where the first one ends: every junction has one user, but the last one another."""
    genes = [[(1, 2, 3, 4)]] * 60 + [[(1, 2, 3, 4), (1, 2, 3)]] * 20 + [[(1, 2, 3), (3, 4)]] * 20
    return _library(tmp_path_factory, genes, "mixed")


def _worth(held, s: float) -> np.ndarray:
    return 1.0 / (1.0 + np.maximum(held - 1.0, 0.0) * s**2)


def _apart(held, distance, s: float) -> float:
    """How far apart the junctions of a pair lie, as the geometric mean over what all fragments are worth."""
    lie = distance != 0.0
    fragments = held[lie] * _worth(held[lie], s)
    return (
        np.exp(np.average(np.log(np.abs(distance[lie])), weights=fragments)) if lie.any() else 0.0
    )


def _slope(one, other, expected, distance, s: float, kept=1.0) -> np.ndarray:
    """The drift likeliest beside each row of the log ratios ``expected``, at one ``√ρ``, where its score is 0: of the
    binomial law at what each pair's fragments are worth, for the part ``kept`` of each, and of one pair besides that
    lies as far apart as the fragments' own pairs do and holds one fragment at either junction."""
    held, far = one + other, np.abs(distance).max(initial=0.0)
    if not far > 0.0:
        return np.zeros(np.shape(expected)[:-1])
    low, high = (np.full(np.shape(expected)[:-1], x / far) for x in (-1e6, 1e6))
    worth, apart = kept * _worth(held, s), _apart(held, distance, s)
    for _ in range(90):
        g = 0.5 * (low + high)
        score = (worth * (one - held * expit(expected + g[..., None] * distance))) @ distance
        rises = score + (1.0 - 2.0 * expit(g * apart)) * apart > 0.0
        low, high = np.where(rises, g, low), np.where(rises, high, g)
    return 0.5 * (low + high)


def _mixture(read, alike, other):
    """``(whole, right)`` of sets, on the last axis, whose three likelihoods are ``read``, ``alike`` and ``other``: a share
    ``m`` of the readings are errors, and a share of the sets, the likeliest at every ``m``, is of another kind. The
    likelihood is summed over a lattice of ``m`` at the density ``2(1 − m)``, finer towards either end, and the other
    number is the mean of ``1 − m``."""
    t = (np.arange(24) + 0.5) / 24
    m = t**2 * (3.0 - 2.0 * t)
    log_weight = np.log(2.0 * (1.0 - m) * 6.0 * t * (1.0 - t) / t.size)
    each = m[(...,) + (None,) * read.ndim]
    kept = np.logaddexp(np.log1p(-each) + read, np.log(each) + alike)
    top = np.maximum(kept, other)
    v, more = np.exp(kept - top), np.exp(other - top) - np.exp(kept - top)
    low, high = np.zeros(v.shape[:-1]), np.ones(v.shape[:-1])
    for _ in range(24):
        e = 0.5 * (low + high)
        rises = (more / (v + e[..., None] * more)).sum(axis=-1) > 0.0
        low, high = np.where(rises, e, low), np.where(rises, high, e)
    logs = (top + np.log(v + low[..., None] * more)).sum(axis=-1)
    logs = logs + log_weight[(...,) + (None,) * (read.ndim - 1)]
    whole = logsumexp(logs, axis=0)
    return whole, np.tensordot(1.0 - m, np.exp(logs - whole), 1)


class Slopes(dict):
    """What a function finds at each ``√ρ``, looked for once."""

    def __init__(self, look):
        self.look = look

    def __missing__(self, root: float):
        self[root] = self.look(root)
        return self[root]


def _left_alone(one, other, offset, distance, root: float, member, by_itself) -> list[float]:
    """The likeliest slopes of RNA that was left alone, at one ``√ρ``. Each pair counts at the chance that its set's
    unevenness is not its own, read at the slope before, again and again as long as that explains the pairs better. It
    is begun twice, at the slope of all pairs and at none."""
    a, apart, found = 1.0 / root**2 - 1.0, _apart(one + other, distance, root), []
    for slope in (float(_slope(one, other, offset, distance, root)), 0.0):
        best = -np.inf
        while True:
            ratio = offset + slope * distance
            law = betabinom.logpmf(one, one + other, a * expit(ratio), a * expit(-ratio)) @ member
            whole = _mixture(law, law, by_itself)[0]
            whole += log_expit(slope * apart) + log_expit(-slope * apart)
            if whole <= best + 1e-6:
                break
            best, end, odds, low, high = whole, slope, by_itself - law, 0.0, 1.0
            # the likeliest share of the other kind, with one set besides that is certain of each (Laplace's rule)
            for _ in range(50):
                e = 0.5 * (low + high)
                rises = (expit(odds + logit(e)) - e).sum() + 1.0 - 2.0 * e > 0.0
                low, high = (e, high) if rises else (low, e)
            kept = (1.0 - expit(odds + logit(e)))[member.argmax(axis=1)]
            slope = float(_slope(one, other, offset, distance, root, kept))
        found.append(end)
    return found


def _by_definition(one, other, offset, distance, least, more, at_rest, sets=None) -> CEL._Weighed:
    """What the pairs show of one form, every integral a sum over a lattice. Of a pair's fragments the first junction
    holds a number that follows the beta-binomial law, whose two parameters are ``1/ρ − 1`` together and lie to each
    other as the junctions are expected to: by ``offset`` where the RNA was left alone, and by ``least + b·more``
    beyond it in the form. ``b`` is 0 at the chance ``at_rest`` and otherwise anything from 0 to 1. Where that chance
    is 0 its density is ``2b`` for RNA that was captured so, and even for RNA that was left alone. ``√ρ`` is anything
    from 0 to 1. The pairs of a set are of one kind (:func:`_mixture`): as the form has it, left alone where the
    difference that was read is an error, or of another kind. Those have an unevenness of their own, any as likely as
    another, or as likely differ by as much as the form expects, one way or the other. RNA that was left alone has no
    set of the first kind, and all the others. The coverage drifts as is likeliest if all sets were of the first kind
    (:func:`_slope`) or if the RNA was left alone (:func:`_left_alone`), whichever explains the pairs best, with the
    same slopes for either. The pair that is counted beside the others for a slope counts here too. The share and its
    error are those of the sets whose readings are right. A coarse lattice shows where anything is held, and a finer
    one is laid there, twice."""
    offset, distance = np.broadcast_to(offset, one.shape), np.broadcast_to(distance, one.shape)
    of = np.arange(one.size) if sets is None else np.asarray(sets)
    member = (of[:, None] == np.unique(of)).astype(float)
    own = 1.0 / ((np.arange(200)[:, None] + 0.5) / 200) ** 2 - 1.0
    law = betabinom.logpmf(one, one + other, own * expit(offset), own * expit(-offset)) @ member
    by_itself = logsumexp(law, axis=0) - np.log(200)
    still = Slopes(lambda root: _left_alone(one, other, offset, distance, root, member, by_itself))

    def summed(b, s, captured: bool):
        """The log likelihood at every ``√ρ`` and ``b``, the mean of the part that is right, and the drift."""
        rows = []
        for root in s:
            a = 1.0 / root**2 - 1.0

            def likely(ratio):
                ratio = offset + ratio
                return (
                    betabinom.logpmf(one, one + other, a * expit(ratio), a * expit(-ratio)) @ member
                )

            ratio, apart = least + np.multiply.outer(b, more), _apart(one + other, distance, root)
            kinds = []
            for slope in (
                _slope(one, other, offset + ratio, distance, root),
                *(np.full(b.size, x) for x in still[root]),
            ):
                drift = slope[:, None] * distance
                alike = likely(0.0 * ratio + drift)
                ways = [likely(way * ratio + drift) for way in (1.0, -1.0)]
                of_another_kind = np.logaddexp(
                    by_itself, np.logaddexp(*ways) - np.log(2.0)
                ) - np.log(2.0)
                mixture = _mixture(ways[0] if captured else alike, alike, of_another_kind)
                besides = np.log(4.0) + log_expit(slope * apart) + log_expit(-slope * apart)
                kinds.append((mixture[0] + besides, mixture[1], slope))
            kinds = np.array(kinds)
            rows.append(np.take_along_axis(kinds, kinds[:, :1].argmax(axis=0)[None], axis=0)[0])
        return np.moveaxis(np.array(rows), 1, 0)

    def lattice(low, high, n):
        return low + (high - low) * (np.arange(n) + 0.5) / n

    def held(log_like, at, apart):
        near = at[log_like > log_like.max() - 25.0]
        return max(near[0] - apart, 0.0), min(near[-1] + apart, 1.0)

    def integral(captured: bool):
        """The log likelihood, and the means of the part that is right, that times ``b`` and ``b²``, and ``√ρ``."""

        def laid(moving: bool):
            """The last lattice, the log of what each of its points stands for and what is found there: over ``√ρ``, and
            over ``b`` too where it is ``moving``."""
            b_ends = s_ends = (0.0, 1.0)
            for n in (20, 12, 24):
                b = lattice(*b_ends, n) if moving else np.zeros(1)
                s, wide = lattice(*s_ends, n), np.ptp(s_ends) / n
                found, right, _ = summed(b, s, captured)
                rising = moving and captured and not at_rest
                density = (
                    2.0 * b if rising else np.full(b.size, 1.0 - at_rest if moving else at_rest)
                )
                weight = np.log(density * wide * (np.ptp(b_ends) / n if moving else 1.0))
                if moving:
                    b_ends = held(found.max(axis=0), b, np.ptp(b_ends) / n)
                s_ends = held(found.max(axis=1), s, wide)
            return b, s, weight, (found, right)

        terms = [laid(True), laid(False)] if at_rest else [laid(True)]
        whole = logsumexp([logsumexp(log_like + weight) for _, _, weight, (log_like, _) in terms])
        means = np.zeros(4)
        for b, at, weight, (log_like, right) in terms:
            held_at = np.exp(log_like + weight - whole)
            means += [
                *(np.sum(held_at * right * b**k) for k in (0, 1, 2)),
                held_at.sum(axis=1) @ at,
            ]
        return whole, means

    (log_captured, (right, share, square, root)), (log_alone, (*_, root_alone)) = map(
        integral, (True, False)
    )
    share, square, chance = share / right, square / right, expit(log_captured - log_alone)
    root = chance * root + (1.0 - chance) * root_alone
    return CEL._Weighed(
        captured=float(log_captured),
        alone=float(log_alone),
        right=float(right),
        share=float(share),
        error=float(np.sqrt(square - share**2)),
        unevenness=float(2.0 * root / np.sqrt(1.0 - root**2)),
        drift=float(
            sum(
                weight * summed(np.array([share]), np.array([root]), captured)[2, 0, 0]
                for weight, captured in ((chance, True), (1.0 - chance, False))
            )
        ),
    )


def _forms(price_one, price_other) -> tuple[CEL._Form, CEL._Form]:
    """The two ways in which RNA may have been captured, at pairs of junctions with these prices by gDNA's readings."""
    own = np.log(price_one), np.log(price_other)
    x, least = own[0] - own[1], pulled(own[0]) - pulled(own[1])
    return CEL._Form(least, x - least, 0.5), CEL._Form(0.0 * x, x, 0.0)


def _weigh(first, second, offset, distance, *forms, sets=None, n_threads=1) -> list[CEL._Weighed]:
    """What the pairs show of each form, every pair a set of its own unless ``sets`` tell otherwise."""
    of = np.arange(first.size) if sets is None else sets
    weigh = CEL._weighing(first, second, offset, distance, of, n_threads)
    return [weigh(form) for form in forms]


def _together(alike: CEL._Weighed, part: CEL._Weighed, pairs: int) -> CaptureResponse:
    """The response where the boundaries are no evidence: a captured library's RNA was captured as gDNA was or in part, each
    as likely as the other."""
    forms = alike, part
    evidence = logsumexp([x.captured for x in forms]) - logsumexp([x.alone for x in forms])
    return CaptureResponse(
        chance=float(expit(evidence)),
        alike=float(expit(alike.log_odds) * alike.right),
        followed=alike.share,
        error=alike.error,
        part=part.right * part.share,
        evidence=float(evidence),
        unevenness=alike.unevenness,
        drift=alike.drift,
        pairs=pairs,
    )


def _reference(lib: Library, field, mass) -> CaptureResponse:
    """The response by its definition, over the pairs that the coordinates give. The same transcripts have ``E[w] − 1``
    starts each at both junctions of a pair, so the shares cancel."""
    one, other = np.array(lib.pairs).T
    held = mass[one] + mass[other] > 0.0
    one, other, price = one[held], other[held], lib.price(field)
    names = sorted(set(lib.users), key=sorted)
    sets = np.array([names.index(lib.users[row]) for row in one])
    pairs = mass[one], mass[other], 0.0, lib.place[one] - lib.place[other]
    forms = _forms(price[one], price[other])
    return _together(*(_by_definition(*pairs, *form, sets) for form in forms), one.size)


def _agree(fit: CaptureResponse, want: CaptureResponse) -> None:
    assert fit.pairs == want.pairs
    assert fit.evidence == pytest.approx(want.evidence, abs=0.1, rel=0.02)
    for name in ("chance", "alike", "followed", "part"):
        assert getattr(fit, name) == pytest.approx(getattr(want, name), abs=0.01), name
    assert fit.error == pytest.approx(want.error, rel=0.05, abs=5e-4)
    assert fit.unevenness == pytest.approx(want.unevenness, rel=0.05)
    assert fit.drift == pytest.approx(want.drift, rel=0.02, abs=5e-3)


def _drawn(lib: Library, efficiency, unevenness: float, rng, depth: float):
    """Fragments drawn as the fit takes them to be, for genes of one pair each: each pair holds some, and its first
    junction a share of them that is itself drawn, from the beta law about what RNA's ``efficiency`` gives."""
    one, other = np.array(lib.pairs).T
    mass = np.zeros(len(lib.at))
    ratio = np.log(efficiency[one]) - np.log(efficiency[other])
    size = 4.0 / unevenness**2
    held = rng.poisson(2.0 * depth * np.exp(rng.normal(size=one.size)))
    share = rng.beta(size * expit(ratio), size * expit(-ratio))
    mass[one] = rng.binomial(held, share)
    mass[other] = held - mass[one]
    return mass


# --- which junctions are compared ----------------------------------------------------------------------------------


def test_a_set_of_transcripts_has_one_name(shuffled):
    """Two junctions carry one name exactly where the same annotated transcripts use both, and one that none uses has no
    share. The annotation is drawn so that many share all of their transcripts and many more all but one. Each junction's
    place is the mean of its transcripts' bases before it along the genome."""
    lib, geo = shuffled, shuffled.junctions
    result = lib.result(lib.field(1), np.ones(geo.n_sj))
    axis = tuple(np.asarray(x, np.int64) for x in (geo.src_region, geo.dst_region, geo.strand))
    share, _, name, place = CEL._annotated_junctions(result, lib.index, lib.regions, PMF, axis, 1)
    np.testing.assert_allclose(place, 1000.0 * np.abs(lib.place), rtol=1e-12)
    assert ((share > 0.0) == [len(own) > 0 for own in lib.users]).all()
    equal = apart_by_one = 0
    for i, j in itertools.combinations(range(geo.n_sj), 2):
        one, other = lib.users[i], lib.users[j]
        assert (name[i] == name[j]) == (one == other), (one, other)
        equal += one == other
        apart_by_one += len(one ^ other) == 1
    assert equal > 100 and apart_by_one > 100


@pytest.mark.parametrize("planted", ["left alone", "in part", "as gDNA", "a fragment or two"])
def test_the_response_is_what_the_pairs_make_of_the_three_hypotheses(shuffled, planted):
    """On the random annotation, at a random field and at counts from a fragment or two to thousands. The pairs are the
    ones that the coordinates give, each at its own price, and every number of the response is what they make of RNA that
    was left alone, captured as gDNA was or captured in part, whatever the shares and the unevenness are."""
    lib, seed = shuffled, len(planted)
    field, rng = lib.field(seed), np.random.default_rng(seed)
    price, depth = lib.price(field), 1.0 if planted == "a fragment or two" else 300.0
    efficiency = {
        "left alone": np.ones(price.size),
        "in part": price**0.3,
        "as gDNA": np.exp(pulled(np.log(price), 0.4)),
        "a fragment or two": price**0.05,
    }[planted]
    mass = lib.draw(efficiency, 0.4, rng, depth=depth)
    fit = lib.fit(field, mass)
    assert fit.pairs > 60
    _agree(fit, _reference(lib, field, mass))


def test_two_junctions_whose_transcripts_differ_are_never_compared(mixed):
    """One shared transcript more on one of them is enough, and so is another one in its place. A thousand times the
    fragments past such a change of transcripts, wherever gDNA reads higher there too, move nothing."""
    lib, field = mixed, mixed.field(2)
    price = lib.price(field)
    mass = lib.draw(np.ones(price.size), 0.2, np.random.default_rng(3))
    before = lib.fit(field, mass)
    # one pair in every gene, before the change where there is one
    assert before.pairs == len(lib.pairs) == 60 + 20 + 20
    contrary, moved = mass.copy(), 0
    for g in range(60, 100):
        last, beyond = lib.row(g, 2, 3), lib.row(g, 3, 4)
        if price[beyond] > price[last]:
            contrary[beyond], moved = 1000.0 * mass[beyond], moved + 1
    assert moved > 12 and before.chance < 0.5
    assert lib.fit(field, contrary) == before


def test_neighbours_along_the_genome_are_compared_and_each_junction_once(tmp_path_factory):
    """Genes of seven exons on either strand, whose readings rise by a factor of three from one junction to the next along
    every second gene and fall along the others, and whose RNA has half of that on the scale of logs. Of the six
    junctions of a gene the first is compared with the second, the third with the fourth and the fifth with the sixth. So
    all pairs differ by one factor, and no two share a junction and with it that junction's own unevenness."""
    lib = _library(tmp_path_factory, [[(1, 2, 3, 4, 5, 6, 7)]] * 40, "long")
    end, start = lib.regions.end, lib.regions.start
    region, boundary = np.ones(end.size), np.ones(end.size - 1)
    step = np.zeros(len(lib.at))
    for row, (a, b) in enumerate(lib.at):
        gene, place = a // GENE, a % GENE // PITCH
        step[row] = place if gene // 2 % 2 else 7 - place
        level = 3.0 ** step[row]
        region[(start >= a) & (end <= b)] = boundary[np.isin(end[:-1], (a, b))] = level
    mass = lib.draw(3.0 ** (0.5 * step), 0.2, np.random.default_rng(3))
    fit = lib.fit((region, boundary), mass)
    assert fit.pairs == 40 * 3 == len(lib.pairs)
    assert len({row for pair in lib.pairs for row in pair}) == 2 * fit.pairs
    _agree(fit, _reference(lib, (region, boundary), mass))


def test_a_synthetic_transcript_is_no_user(tmp_path_factory):
    """The spans that the index adds for nascent RNA are not counted as users, and neither is a transcript of several
    exons that is marked as synthetic. Genes of five exons, whose second transcript ends at the second: the first junction
    has a user more than the three after it, and one pair is left. Without that user the four make two."""
    lib = _library(tmp_path_factory, [[(1, 2, 3, 4, 5), (1, 2)]] * 20, "synthetic")
    field, t_df = lib.field(2), lib.index.t_df
    mass = lib.draw(lib.price(field), 0.2, np.random.default_rng(3))
    second = t_df["t_id"].isin([f"g{g}t1" for g in range(20)])
    assert t_df["is_synthetic"].any() and second.sum() == 20
    assert lib.fit(field, mass).pairs == 20
    lib.index.t_df = t_df.assign(is_synthetic=t_df["is_synthetic"] | second)
    assert lib.fit(field, mass).pairs == 40


def test_a_pair_without_a_fragment_shows_nothing(paired):
    """Two junctions with no fragment on either are not compared. One fragment on one of them is enough."""
    lib, field = paired, paired.field(5)
    mass = lib.draw(lib.price(field), 0.1, np.random.default_rng(5)) + 1.0
    assert lib.fit(field, mass).pairs == len(lib.pairs) == 200
    mass[np.array(lib.pairs[:50]).ravel()] = 0.0
    assert lib.fit(field, mass).pairs == 150
    mass[lib.pairs[0][0]] = 1.0
    assert lib.fit(field, mass).pairs == 151


def test_the_shares_of_the_length_law_are_taken_off(tmp_path_factory):
    """Every gene's third exon is 60 bases long, so a fragment at the junction before it often reaches past the one
    after it, and the junction beside the short exon holds fewer fragments than the one before. Where the readings are
    lower beside the short exon too, that would look like capture. The shares of the length law account for it."""
    short, rows = 60, []
    for g in range(200):
        a = 6000 * g
        for s, e in ((1000, 1400), (2000, 2400), (3000, 3000 + short), (4000, 4400)):
            rows.append(
                f"chr1\tt\texon\t{a + s + 1}\t{a + e}\t.\t+\t.\t"
                f'gene_id "g{g}"; transcript_id "t{g}";\n'
            )
    index = build_test_index(tmp_path_factory, "".join(rows), 1_201_000, "short")
    regions = RegionArrays.from_index(index)
    geo = build_sj_geometry_arrays(index)
    pieces = CEL.object_shares(CEL.transcript_pieces(index, regions), PMF)
    at = np.flatnonzero(pieces.is_junction)
    share = np.zeros(geo.n_sj)
    below = pieces.piece[pieces.cut_row[at]]
    share[[int(np.flatnonzero(geo.src_region == b)[0]) for b in below]] = pieces.cut_share[at]
    place = regions.end[geo.src_region] % 6000 // 1000
    by_place = [share[place == k].mean() for k in (1, 2, 3)]
    assert by_place[0] > 1.2 * by_place[1] == pytest.approx(1.2 * by_place[2])
    level = np.where(place == 1, 30.0, 3.0)
    region, boundary = np.ones(regions.n_regions), np.ones(regions.n_regions - 1)
    for a, b, own in zip(geo.src_region, geo.dst_region, level):
        region[a + 1 : b] = boundary[[a, b - 1]] = own
    mass = np.random.default_rng(2).poisson(20.0 * share)
    result = capture_result(regions, region, 1e-3, boundary=boundary, saturation=CAP, sj_mass=mass)
    fit = fit_capture_response(result, index, regions, PMF)
    assert fit.pairs == 200 and fit.chance < 0.05
    # where every place is read alike the junctions' prices are, whatever their shares, and there is nothing to follow
    region, boundary = (np.full(n, 30.0) for n in (region.size, boundary.size))
    result = capture_result(regions, region, 1e-3, boundary=boundary, saturation=CAP, sj_mass=mass)
    fit = fit_capture_response(result, index, regions, PMF)
    assert fit.evidence == pytest.approx(0.0, abs=1e-3)
    assert (fit.followed, fit.error) == pytest.approx(FOLLOWED, abs=1e-3)


# --- a planted library is found, within what the fit says it knows of it --------------------------------------------


@pytest.fixture
def forms(monkeypatch) -> list:
    """What the pairs showed of the two forms at each fit: the response leaves out the stated error of the part."""
    seen, weighing = [], CEL._weighing

    def spied(*pairs, **kwargs):
        weigh, shown = weighing(*pairs, **kwargs), []
        seen.append(shown)

        def weighed(form):
            shown.append(weigh(form))
            return shown[-1]

        return weighed

    monkeypatch.setattr(CEL, "_weighing", spied)
    return seen


UNEVENNESS = pytest.mark.parametrize("unevenness", [0.01, 0.3, 1.0])


@UNEVENNESS
@pytest.mark.parametrize("followed", [0.0, 0.5, 1.0])
def test_rna_captured_as_gdna_was_is_found_with_what_it_follows(paired, followed, unevenness):
    """RNA that follows nothing of what captured places differ by, half of it, or all. That leaves no doubt that the
    library was captured, and its RNA as its gDNA was, at next to all of the genes. The share found lies within three of
    its stated errors of the one planted, and the unevenness is found beside it."""
    for seed in range(2):
        field, rng = paired.field(seed), np.random.default_rng(seed)
        efficiency = np.exp(pulled(np.log(paired.price(field)), followed))
        fit = paired.fit(field, _drawn(paired, efficiency, unevenness, rng, 300.0))
        assert fit.chance > 1.0 - 1e-9 and fit.alike > 0.9
        assert fit.error < 0.2 and abs(fit.followed - followed) < 3.0 * fit.error + 0.03, fit
        assert fit.unevenness == pytest.approx(unevenness, abs=0.03 + 0.2 * unevenness)


@UNEVENNESS
def test_rna_captured_in_part_is_found_with_its_share(paired, forms, unevenness):
    """RNA that has three tenths of every log efficiency, as where RNA that met no probe was mixed in. The library was
    captured for certain, and the share lies within three of its errors. The readings that are taken for errors come off
    what is applied: few, but where junctions differ by as much by themselves."""
    for seed in range(2):
        field, rng = paired.field(seed), np.random.default_rng(seed)
        fit = paired.fit(field, _drawn(paired, paired.price(field) ** 0.3, unevenness, rng, 300.0))
        _, part = forms[-1]
        assert fit.chance > 1.0 - 1e-6 and part.right > (0.9 if unevenness < 1.0 else 0.7)
        assert fit.part == pytest.approx(part.right * part.share, rel=1e-12)
        assert abs(part.share - 0.3) < 3.0 * part.error + 0.03, (fit, part)
        assert part.unevenness == pytest.approx(unevenness, abs=0.05 + 0.25 * unevenness)


@UNEVENNESS
def test_readings_that_rna_does_not_follow_are_no_capture(paired, unevenness):
    """Readings from 1 to 100, and RNA that was left alone. Though the boundaries of the exons are raised for certain the
    library is taken for uncaptured, and gDNA's efficiencies and RNA's stay near 1 at every place: under a seventh of the
    log of what was read is left of any. So it is for the middle one of five libraries: where evidence is weighed, one in
    some twenty may look captured by chance."""
    fits = []
    for seed in range(5):
        field, rng = paired.field(seed), np.random.default_rng(seed)
        mass = _drawn(paired, np.ones(len(paired.at)), unevenness, rng, 300.0)
        fits.append((paired.fit(field, mass, boundaries_raised=1.0), paired.result(field, mass)))
    fit, result = sorted(fits, key=lambda each: each[0].chance)[2]
    assert fit.chance < 0.14
    gdna = captured_as_gdna(result, fit)
    for calibration in (gdna, captured_as_rna(gdna, fit)):
        for efficiency in CEL._efficiencies(calibration):
            assert np.log(efficiency).max() < 0.14 * np.log(100.0)


def _misread(lib: Library, genes: int, depth: float, rng):
    """``(field, mass)`` of a panel that covers every gene evenly, at the level ``CAP`` with 2 % of error, but that in this
    many ``genes`` one junction's place holds no gDNA by chance and reads as uncaptured. RNA was captured there like
    everywhere, and these genes hold ``depth`` fragments a junction."""
    start, end = lib.regions.start, lib.regions.end
    field = tuple(CAP * np.exp(rng.normal(0.0, 0.02, n)) for n in (end.size, end.size - 1))
    mass = lib.draw(np.ones(len(lib.at)), 0.1, rng)
    for one, other in lib.pairs[:genes]:
        a, b = lib.at[one]
        field[0][(start >= a) & (end <= b)] = field[1][np.isin(end[:-1], (a, b))] = 1.0
        mass[[one, other]] = depth
    return field, mass


@pytest.mark.parametrize("genes", [1, 4, 12])
def test_a_few_misread_genes_do_not_decide_for_a_library(paired, genes):
    """A panel that tiles every gene shows no contrast but where a reading is an error, and there RNA refutes it. Were
    the readings right at a part ``r`` of the genes, with the density ``2r``, then ``n`` that are not leave ``∫ 2r(1 −
    r)ⁿ dr``. So they cost ``log((n + 1)(n + 2)/2)``, whether they hold a hundred fragments or a million, and a boundary's
    worth more or less for the readings' small errors. With one unevenness for all pairs and no such errors one gene of
    a million fragments cost 5 nats and more, and twelve cost 60."""
    costs = np.log((genes + 1.0) * (genes + 2.0) / 2.0)
    for depth in (1e2, 1e4, 1e6):
        field, mass = _misread(paired, genes, depth, np.random.default_rng(genes))
        fit = paired.fit(field, mass)
        assert -costs - 1.4 < fit.evidence < 0.0, (depth, fit)


@pytest.mark.parametrize("genes", [6, 24, 60])
def test_genes_that_the_annotation_lacks_show_no_capture(paired, genes):
    """RNA that was left alone and readings from 1 to 100 that are false. In some genes a transcript that the annotation
    lacks begins between the two junctions, so one of them holds a third to a four-hundredth of the other's fragments.
    Some of those happen to lie as the readings do, which a captured part of the genes would explain, and all of them
    pull at the drift. They are of a kind of their own under every hypothesis, and have no part in the drift."""
    lib, found = paired, []
    for seed in range(4):
        rng = np.random.default_rng(100 + seed)
        mass = lib.draw(np.ones(len(lib.at)), 0.1, rng)
        for at in rng.permutation(len(lib.pairs))[:genes]:
            mass[lib.pairs[at][rng.integers(2)]] /= np.exp(rng.uniform(1.0, 6.0))
        found.append(lib.fit(lib.field(seed), np.round(mass)).evidence)
    assert np.median(found) < 0.0 and max(found) < 1.0, found


@pytest.mark.parametrize("sets", [1, 2, 10])
def test_no_set_of_transcripts_decides_for_a_library(sets):
    """However many fragments it holds, however far apart its readings are and however well its RNA follows them or
    refutes them: a set that differs as the readings do may do so by chance, and one that does not may be misread. Of
    ``n`` sets that follow the evidence is ``log(2·4ⁿ)`` at most, and of ``n`` that refute the readings
    ``log((n + 1)(n + 2)/2)``."""
    price = np.array([np.full(sets, CAP), np.ones(sets)])
    none, whole = np.zeros(sets), np.full(sets, 1e6)
    for followed in (True, False):
        first = np.round(whole * (CAP / (1.0 + CAP) if followed else 0.5))
        fits = _weigh(first, whole - first, none, none, *_forms(*price))
        found = _together(*fits, sets).evidence
        if followed:
            assert 0.5 * sets < found < np.log(2.0) + sets * np.log(4.0)
        else:
            assert -np.log((sets + 1.0) * (sets + 2.0) / 2.0) < found + 1e-6 < -0.5


@pytest.mark.parametrize("lacking", [0.03, 0.1])
@pytest.mark.parametrize("read", [0.02, 0.5])
@pytest.mark.parametrize("pairs", [1, 4])
def test_uncaptured_rna_shows_no_capture_among_thousands_of_genes(pairs, read, lacking):
    """What a set adds by chance is small, and a library holds thousands of them. Genes of one pair of junctions and of
    four, RNA that was left alone and is more even in one gene than in the next, and false readings that are 50 at a
    part of the junctions, a fiftieth or half, and 1 at the others. In 3 or 10 of 100 genes a transcript that the
    annotation lacks begins between two junctions. Where nothing but chance makes such genes lie as the readings do,
    as many lie the other way, and the one is no evidence without the other. All the other genes ignore the readings,
    and that is evidence against capture. A form whose share may be next to 0 must not hide behind them."""
    found, genes = [], 4_000 // pairs
    of = np.repeat(np.arange(genes), pairs)
    for seed in range(2):
        rng = np.random.default_rng(seed)
        uneven = 0.2 * np.exp(rng.normal(0.0, 0.7, genes))[of]
        ratio = rng.normal(0.0, 1.0, of.size) * uneven
        lacks = (rng.random(genes) < lacking)[of] & (np.arange(of.size) % pairs == 0)
        ratio += lacks * rng.choice([-1.0, 1.0], of.size) * rng.uniform(1.0, 6.0, of.size)
        held = 1 + rng.poisson(100.0 * np.exp(rng.normal(0.0, 1.0, genes))[of])
        first = rng.binomial(held, expit(ratio)).astype(float)
        price = np.where(rng.random((2, of.size)) < read, CAP, 1.0)
        none = np.zeros(of.size)
        fits = _weigh(first, held - first, none, none, *_forms(*price), sets=of, n_threads=8)
        found.append(_together(*fits, of.size).evidence)
    assert max(found) < -1.0 and np.mean(found) < -3.0, found


@pytest.mark.parametrize("drift", [0.8, 2.0])
def test_rna_that_thins_out_from_its_end_shows_no_capture(paired, drift):
    """Coverage rises towards the 3' ends, as of RNA that broke and was selected by its tail. False readings are made from
    that RNA, so they rise with it, and RNA seems to follow them. A drift explains it as well, so the pairs show next
    to nothing for capture."""
    lib, rng = paired, np.random.default_rng(int(10 * drift))
    one, other = np.array(lib.pairs).T
    field, lean = np.ones(len(lib.at)), np.exp(drift * lib.place)
    reading = lib.towards_the_end(3.0)
    fit = lib.fit(reading, lib.draw(field * lean, 0.3, rng))
    price = lib.price(reading)
    assert (np.sign(price[one] - price[other]) == np.sign(lib.place[one] - lib.place[other])).all()
    assert fit.evidence < 0.7 and fit.chance < 0.7


@pytest.mark.parametrize("drift", [-1.0, 2.0])
def test_capture_is_found_beside_a_drift(paired, drift):
    """The probes lie wherever they do, and the drift along every transcript alike, so neither hides the other."""
    lib, field, rng = paired, paired.field(12), np.random.default_rng(12)
    rna = np.exp(pulled(np.log(lib.price(field)), 0.6)) * np.exp(drift * lib.place)
    fit = lib.fit(field, lib.draw(rna, 0.2, rng))
    assert fit.chance > 1.0 - 1e-6 and fit.alike > 0.8
    assert fit.drift == pytest.approx(drift, abs=0.3)


@pytest.mark.parametrize("depth", [100.0, 100_000.0])
def test_readings_that_differ_by_their_errors_are_no_evidence_against_capture(paired, depth):
    """A panel that tiles its genes: every place is captured alike, and its reading lies some 5 % off the one level. RNA
    does not follow the errors, and the deeper the library the more surely that shows. It is no evidence against capture:
    of the two forms the one that follows nothing remains, half of the one form and a quarter of both, which costs 1.4
    nats at any depth. Nor is it evidence for it."""
    evidence = []
    for seed in range(6):
        rng, n = np.random.default_rng(seed), paired.regions.n_regions
        field = tuple(CAP * np.exp(rng.normal(0.0, 0.05, size)) for size in (n, n - 1))
        mass = paired.draw(np.full(len(paired.at), CAP), 0.3, rng, depth)
        evidence.append(paired.fit(field, mass).evidence)
    assert min(evidence) > -1.5 and np.median(evidence) < 0.5


def _read_with_errors(lib: Library, rng, error: float):
    """``(captured, reading)``, each a field: of every gene one junction or both lie in captured sequence at the level
    ``CAP``, their exons' edges and their intron with them, and the rest of the genome at 1. gDNA reads every captured
    place with an ``error``, a standard deviation of its log."""
    start, end = lib.regions.start, lib.regions.end
    region, boundary = np.ones(end.size), np.ones(end.size - 1)
    for a, b in lib.at:
        if rng.random() < 0.6:
            region[(start >= a) & (end <= b)] = boundary[np.isin(end[:-1], (a, b))] = CAP
    truth = region, boundary
    off = (np.where(c > 1.0, rng.normal(0.0, error, c.size), 0.0) for c in truth)
    return truth, tuple(c * np.exp(e) for c, e in zip(truth, off, strict=True))


def test_rnas_efficiencies_are_nearer_to_the_truth_than_the_readings_they_are_made_of(paired):
    """RNA was captured as gDNA was, and gDNA's readings of the captured places are a quarter off, some by more than a
    half. The library was captured, and RNA as gDNA was at nearly all of the genes. It does not follow what the readings
    differ by among captured places, so but for the genes left its efficiencies lie at most half as far from the planted
    ones as the readings do, and a quarter as far on average. What was not captured stays at 1."""
    for seed in range(3):
        rng = np.random.default_rng(seed)
        truth, read = _read_with_errors(paired, rng, 0.25)
        mass = paired.draw(paired.price(truth), 0.3, rng)
        fit = paired.fit(read, mass)
        assert fit.chance > 1.0 - 1e-9 and fit.alike > 0.8 and fit.followed < 0.3
        reached = fit.alike + (1.0 - fit.alike) * fit.part
        gdna = captured_as_gdna(paired.result(read, mass), fit)
        for own, planted, reading in zip(
            CEL._efficiencies(captured_as_rna(gdna, fit)), truth, read, strict=True
        ):
            off = np.abs(np.log(own) / reached - np.log(planted))
            wrong = np.abs(np.log(reading / planted))
            assert off.max() < 0.5 * wrong.max() and off.mean() < 0.25 * wrong.mean()
            np.testing.assert_array_equal(own[planted == 1.0], 1.0)


@pytest.mark.parametrize(("unevenness", "short"), [(0.3, 0.1), (0.5, 0.2)])
def test_a_share_is_understated_where_two_places_differ_by_a_factor(paired, unevenness, short):
    """Coverage that is uneven by factors, a normal of the logs, alike at every pair however far apart its readings. The
    fit takes those that lie far apart for the more uneven ones, so it finds less than the full share that is planted.
    Nor does it find any library uncaptured for it."""
    found = []
    for seed in range(6):
        field, rng = paired.field(seed), np.random.default_rng(seed)
        fit = paired.fit(field, paired.draw(paired.price(field), unevenness, rng))
        assert fit.chance > 0.99
        found.append((fit.followed, fit.part))
    assert np.all((1.0 - short < np.mean(found, axis=0)) & (np.mean(found, axis=0) < 1.0))


@pytest.mark.parametrize(
    ("followed", "depth", "below"), [(0.5, 300.0, 0.6), (0.5, 0.5, 1.5), (0.8, 0.5, 2.0)]
)
def test_the_stated_error_is_how_far_off_the_share_is(paired, followed, depth, below):
    """Over 20 libraries drawn at one share, how far the one found lies from it scatters by one stated error. At hundreds
    of fragments a junction it is next to the planted one on average. At one fragment a junction the pairs leave much of
    what was thought before, that RNA may follow nothing, and it lies below by up to two errors."""
    field = paired.field(7, highest=20.0)
    efficiency, off = np.exp(pulled(np.log(paired.price(field)), followed)), []
    for seed in range(20):
        mass = _drawn(paired, efficiency, 0.3, np.random.default_rng(seed), depth)
        fit = paired.fit(field, mass)
        off.append((fit.followed - followed) / fit.error)
    assert (np.median(mass) <= 1.0) == (depth < 1.0)
    assert -below < np.mean(off) < 0.6 and np.std(off) == pytest.approx(1.0, abs=0.4)


@pytest.mark.parametrize("pairs", [1, 3, 10])
def test_a_stated_chance_is_right_as_often_as_it_is_stated(pairs):
    """Libraries drawn as the fit takes them to be, every second one captured, and of these one half as gDNA was and the
    other in part. In a part of the genes, another in every library, the readings are errors. The chances
    of capture sum to the number of the captured ones, and no more than one in 99 of the others passes odds of 99,
    however few the pairs. Three standard errors of the draws are allowed. That a few genes may be of another kind costs
    nothing where none is."""
    rng, n = np.random.default_rng(pairs), 160
    chance = np.empty(n)
    for i in range(n):
        price = 100.0 ** rng.random((2, pairs))
        offset, s = rng.normal(0.0, 0.3, pairs), rng.random()
        captured, as_gdna = i % 2 == 1, i % 4 == 1
        forms = _forms(*price)
        share = rng.random() * (rng.random() < 0.5) if as_gdna else np.sqrt(rng.random())
        form = forms[0 if as_gdna else 1]
        ratio = form.least + share * form.more
        right = rng.random(pairs) < np.sqrt(rng.random())
        ratio = offset + captured * right * ratio
        size, held = 1.0 / s**2 - 1.0, rng.integers(1, 400, pairs)
        one = rng.binomial(held, rng.beta(size * expit(ratio), size * expit(-ratio))).astype(float)
        pair = one, held - one, offset, np.zeros(pairs)
        chance[i] = _together(*_weigh(*pair, *forms), pairs).chance
    captured = np.arange(n) % 2 == 1
    known = np.sqrt((chance * (1.0 - chance)).sum())
    assert abs((captured - chance).sum()) < 3.0 * known + 0.5
    assert (chance[~captured] > 0.99).sum() <= n / 2 / 99.0 + 3.0 * np.sqrt(n / 2 / 99.0)


def test_a_response_lies_between_0_and_1(paired):
    """RNA may lie against the readings, or above them. The first is as strange in a captured library as in any, and no
    evidence for capture. The second is RNA captured as gDNA is, and no more, but for the unevenness."""
    field, rng = paired.field(8), np.random.default_rng(8)
    against, above = (
        paired.fit(field, paired.draw(paired.price(field) ** power, 0.1, rng))
        for power in (-0.5, 1.6)
    )
    assert against.evidence < 0.05
    assert all(0.0 <= x <= 1.0 for x in (against.alike, against.followed, against.part))
    assert above.chance > 1.0 - 1e-9
    assert all(0.93 < x <= 1.0 for x in (above.alike, above.followed, above.part))


# --- no evidence is no response -------------------------------------------------------------------------------------


@pytest.mark.parametrize("isoforms", [[(1,)], [(1, 2)], [(1, 2), (1, 3), (2, 3)]])
def test_without_a_pair_the_rna_is_uninformative(tmp_path_factory, isoforms):
    """No junction, one in every gene, or three that differ in their transcripts. The library was captured as likely as
    not, its RNA as its gDNA was or in part, and nothing is known of any share. Boundaries that are raised for
    certain make it four to one, and no more."""
    lib = _library(tmp_path_factory, [isoforms] * 5, "none")
    fit = lib.fit(lib.field(1), np.full(lib.junctions.n_sj, 100.0))
    assert (fit.chance, fit.evidence, fit.pairs) == pytest.approx((0.5, 0.0, 0), abs=1e-12)
    found = fit.alike, fit.followed, fit.error, fit.part
    assert found == pytest.approx((ALIKE, *FOLLOWED, PART))
    raised = lib.fit(lib.field(1), np.full(lib.junctions.n_sj, 100.0), boundaries_raised=1.0)
    assert raised.chance == pytest.approx(0.8)


def test_a_library_without_a_reading_was_not_captured(paired):
    """Where gDNA shows no capture there is none for RNA to follow, whatever the junctions hold and however high the
    boundaries lie."""
    flat = np.ones(paired.regions.n_regions), np.ones(paired.regions.n_regions - 1)
    mass = np.random.default_rng(1).integers(0, 500, paired.junctions.n_sj)
    result = paired.result(flat, mass, weight=0.0, boundaries_raised=1.0)
    fit = fit_capture_response(result, paired.index, paired.regions, PMF)
    assert fit == CaptureResponse(chance=0.0)


@pytest.mark.parametrize("apart", [0.0, 1e-15, 1e-12, 1e-8, 1e-5])
def test_readings_that_are_all_alike_are_uninformative(paired, apart):
    """Every junction at one level: RNA may have been raised by it or not, and the pairs cannot show which. Nor can they
    where the levels differ in their last digits alone, as an evenly captured library's do after the arithmetic. How
    uneven the library is they show all the same."""
    rng, n = np.random.default_rng(1), paired.regions.n_regions
    level = tuple(30.0 * (1.0 + apart * rng.normal(size=n - k)) for k in (0, 1))
    fit = paired.fit(level, paired.draw(paired.price(level), 0.4, rng))
    assert fit.pairs == 200 and fit.evidence == pytest.approx(0.0, abs=1e-2)
    found = fit.alike, fit.followed, fit.error, fit.part
    assert found == pytest.approx((ALIKE, *FOLLOWED, PART), abs=1e-2)
    assert fit.unevenness == pytest.approx(0.4, rel=0.2)


@pytest.mark.parametrize("part", [None, 0.0, 0.25])
def test_the_boundaries_evidence_and_the_pairs_are_added_up(paired, part):
    """The odds that the library was captured are those of the pairs times four times the chance that the boundaries of
    its exons are raised. Raised for certain they are evidence for capture at four to one and no more, however many they
    are, for RNA raises them too. Boundaries that are not raised are evidence against it, and where they cannot be, as
    where no gene has an intron, the library was not captured, and every number stays finite. How its RNA was the pairs
    alone show."""
    field, rng = paired.field(3, highest=3.0), np.random.default_rng(3)
    mass = np.zeros(paired.junctions.n_sj)
    if part is not None:
        mass = paired.draw(paired.price(field) ** part, 1.0, rng, depth=5.0)
    alone = paired.fit(field, mass)
    assert 0.01 < alone.chance < 0.99 and (alone.evidence == 0.0) == (part is None)
    assert alone.chance == pytest.approx(expit(alone.evidence), rel=1e-12)
    for raised in (0.0, 1e-12, 0.1, 0.7, 1.0):
        both = paired.fit(field, mass, boundaries_raised=raised)
        odds = 4.0 * raised * np.exp(alone.evidence)
        assert both.chance == pytest.approx(odds / (1.0 + odds), rel=1e-9)
        assert dataclasses.replace(both, chance=alone.chance) == alone
        assert np.all(np.isfinite(dataclasses.astuple(both)))


@pytest.mark.parametrize("trusted", [1.0, 0.25, 0.01, 0.0])
def test_evidence_for_capture_counts_as_far_as_readings_are_measured_and_against_in_full(
    paired, trusted
):
    """RNA that a reading was made from follows it, whether or not the library was captured. So where the strands measured
    little of the gDNA, RNA that follows shows less, and at 0 nothing. A reading that RNA refutes all the same is refuted.
    How the RNA was captured is stated as the pairs show it. In a weakly stranded library, a quarter of whose strands'
    information is left and whose boundaries are not raised, RNA that follows clearly still shows capture, and then the
    readings are applied in full, as in a stranded one."""
    lib, field, rng = paired, paired.field(3), np.random.default_rng(3)
    for power, sign in ((1.0, 1), (0.0, -1)):
        mass = lib.draw(lib.price(field) ** power, 0.2, rng)
        full = lib.fit(field, mass, boundaries_raised=0.01)
        fit = lib.fit(field, mass, boundaries_raised=0.01, readings_trusted=trusted)
        assert np.sign(full.evidence) == sign and abs(full.evidence) > 3.0
        counted = full.evidence * (trusted if sign > 0 else 1.0)
        assert fit.chance == pytest.approx(expit(np.log(4.0 * 0.01) + counted), rel=1e-9)
        assert dataclasses.replace(fit, chance=full.chance) == full
        if sign > 0 and trusted == 0.25:
            result = lib.result(field, mass, readings_trusted=trusted)
            assert captured_as_gdna(result, fit).gdna_capture_saturation > 0.99 * CAP


# --- what the result does not depend on -----------------------------------------------------------------------------


@pytest.mark.parametrize("kept", [0.0, 0.16, 0.45, 0.55, 1.0])
def test_a_captured_library_that_loses_its_strands_is_told(paired, kept):
    """For the part of its information that a strand loses, a library is likelier captured than not. So a certain capture
    is told where a strand keeps less than half, one that only the boundaries show where it keeps less than three
    eighths, for they are worth four to one, and never one that they do not show at all or that RNA refutes, whatever
    the readings are."""
    field, rng = paired.field(3), np.random.default_rng(3)
    nothing = np.zeros(paired.junctions.n_sj)
    follows, alone = (paired.draw(paired.price(field) ** power, 0.2, rng) for power in (1.0, 0.0))
    for mass, raised, limit in (
        (follows, 1.0, 0.5),
        (nothing, 1.0, 0.375),
        (nothing, 0.2, 0.0),
        (follows, 0.0, 0.0),
        (alone, 1.0, 0.0),
    ):
        fit = paired.fit(field, mass, boundaries_raised=raised, strand_information=kept)
        assert fit.unstranded == ((1.0 - kept) * fit.chance > 0.5) == (kept < limit), fit


def test_the_result_depends_on_neither_the_threads_nor_the_junctions_order(shuffled):
    lib, rng, geo = shuffled, np.random.default_rng(6), shuffled.junctions
    field = lib.field(6)
    mass = lib.draw(lib.price(field) ** 0.05, 0.3, rng)
    fit, order = lib.fit(field, mass), rng.permutation(mass.size)
    assert 0.0 < fit.chance < 1.0 and 0.0 < fit.followed < 1.0 and 0.0 < fit.part < 1.0
    for n_threads in (2, 8):
        assert lib.fit(field, mass, n_threads=n_threads) == fit
    other = SpliceJunctionGeometry(*(getattr(geo, f.name)[order] for f in dataclasses.fields(geo)))
    result = lib.result(field, mass[order])
    assert fit_capture_response(result, lib.index, lib.regions, PMF, junctions=other) == fit


def test_the_annotation_is_read_a_block_at_a_time(shuffled, monkeypatch):
    """A set of transcripts that lies in several blocks has the one name, and its shares are summed over them."""
    lib, field = shuffled, shuffled.field(6)
    mass = lib.draw(lib.price(field) ** 0.3, 0.3, np.random.default_rng(6))
    whole = lib.fit(field, mass)
    monkeypatch.setattr(CEL, "CONSTANTS", replaced(CONSTANTS, "resources.share_block_rows", 7))
    assert len(CEL._blocks(CEL._spans(lib.index, lib.regions))) > 100
    by_block = dataclasses.astuple(lib.fit(field, mass))
    assert by_block == pytest.approx(dataclasses.astuple(whole), rel=1e-9)


# --- what any set of pairs shows ------------------------------------------------------------------------------------


def _any_pairs(rng, n: int):
    """``(first, second, offset, price)`` of ``n`` pairs: counts from a fragment to hundreds, offsets and readings near
    to each other and far apart, RNA that follows them, does not or runs against them, and any unevenness."""
    price = CAP ** (rng.random((2, n)) * rng.choice([0.1, 0.5, 1.5]))
    offset = rng.normal(0.0, 0.3, n)
    y = offset + rng.choice([-0.5, 0.0, 0.3, 1.0]) * np.log(price[0] / price[1])
    y += rng.normal(0.0, rng.choice([0.0, 0.1, 0.3, 1.0]), n)
    held = 1 + rng.poisson(rng.choice([1.0, 30.0, 1000.0]) * rng.exponential(size=n))
    first = rng.binomial(held, expit(y)).astype(float)
    return first, held - first, offset, price


@pytest.mark.parametrize("size", [1e-3, 3.0, 1e3, 1e8])
def test_the_compiled_likelihood_is_the_beta_binomial_law(size):
    """Beside scipy's, but for the binomial coefficients, at counts from none to a hundred thousand, junctions that
    expect a thousand times each other's fragments, and fragments all but alike to all but independent. It is summed
    over the pairs of each set, and one without a pair shows nothing."""
    rng = np.random.default_rng(1)
    first, second = np.floor(10.0 ** rng.uniform(-1.0, 5.0, (2, 60)))
    ratio, of = rng.normal(0.0, 3.0, 60), rng.integers(0, 7, 60)
    law = betabinom.logpmf(first, first + second, size * expit(ratio), size * expit(-ratio))
    law += np.log(first + second + 1.0) + betaln(first + 1.0, second + 1.0)
    found = split_log_likelihood(first, second, ratio, size, of, 8)
    assert found == pytest.approx(np.bincount(of, law, 8), rel=1e-9, abs=1e-4)
    # a ratio that no double holds: the split it makes certain costs nothing, and the other is as good as impossible
    one, none, only = np.array([25.0]), np.array([0.0]), np.zeros(1, np.int64)
    for steep in (800.0, 1e6):
        (sure,) = split_log_likelihood(one, none, np.array([steep]), size, only, 1)
        (never,) = split_log_likelihood(one, none, np.array([-steep]), size, only, 1)
        assert sure == pytest.approx(0.0, abs=1e-6) and -np.inf < never < -300.0
    for astray in (-1, 8):
        with pytest.raises(ValueError, match="set lies past the last"):
            split_log_likelihood(first, second, ratio, size, np.full(60, astray), 8)


RULE = *unit_leggauss(CONSTANTS.calibration.integral_nodes, 1)[:2], 14.0


@pytest.mark.parametrize("sets", [1, 3, 30, 300])
def test_the_compiled_mixture_is_its_definition(sets):
    """Against the sum over a lattice: sets that agree with their readings, that refute them, that are of another kind
    or show nothing, in every proportion, with evidence from a tenth of a nat to hundreds."""
    rng = np.random.default_rng(sets)
    for _ in range(12):
        alike = -rng.exponential(30.0, sets)
        differs = rng.random(sets) < rng.random()
        read = alike + differs * rng.choice([0.1, 1.0, 5.0, 100.0]) * rng.normal(0.5, 1.0, sets)
        other = alike + rng.normal(-3.0, 3.0, sets)
        found = mixed_log_likelihood(read, alike, other, *RULE)
        want = _mixture(read, alike, other)
        assert found[0] == pytest.approx(want[0], abs=0.01)
        assert found[1] == pytest.approx(want[1], abs=0.003)


@pytest.mark.parametrize("sets", [1, 2, 500])
def test_what_no_share_of_errors_moves_is_the_likeliest_share_of_the_other_kind(sets):
    """Where no set is likelier as it was read than alike, nothing is known of how many readings are errors. What is left
    is the mixture of two laws at its likeliest share: that of the closed form for sets that are certain of either
    kind, none where the other kind is the lesser everywhere, all where it is the greater. Sets that are as likely one way
    as any other are weighed too."""
    rng = np.random.default_rng(sets)
    alike, kinds = -rng.exponential(5.0, sets), np.arange(sets) % 5 == 0
    entropy = sum(n * np.log(n / sets) for n in (kinds.sum(), sets - kinds.sum()) if n)
    for other, more in (
        (alike + np.where(kinds, 60.0, -60.0), 60.0 * kinds.sum() + entropy),
        (alike - 2.0, 0.0),
        (alike + 2.0, 2.0 * sets),
        (alike, 0.0),
        (alike + 900.0, 900.0 * sets),
    ):
        whole, right = mixed_log_likelihood(alike, alike, other, *RULE)
        assert whole == pytest.approx(alike.sum() + more, abs=1e-6)
        assert right == pytest.approx(RIGHT)


@pytest.mark.parametrize(("follow", "refute"), [(0, 10), (5_000, 5_000), (30_000, 3), (3, 30_000)])
def test_sets_that_are_certain_weigh_a_form_as_counts_do(follow, refute):
    """Of ``a`` sets that certainly follow a form and ``b`` that certainly do not, the integral over the share of the
    errors is that of ``2 (1 − m)ᵃ⁺¹ mᵇ``: a beta function, however many the sets."""
    read = np.r_[np.zeros(follow), np.full(refute, -1000.0)]
    alike, other = -1000.0 - read, np.full(read.size, -3000.0)
    whole, right = mixed_log_likelihood(read, alike, other, *RULE)
    assert whole == pytest.approx(np.log(2.0) + betaln(refute + 1.0, follow + 2.0), abs=1e-4)
    assert right == pytest.approx((follow + 2.0) / (follow + refute + 3.0), abs=1e-6)


def test_the_likeliest_share_of_the_other_kind_is_found_beside_one_set_that_is_none():
    """Ten sets favour the other kind by 0.4 and one is certainly not of it. With ``c = exp(0.4) − 1`` the sum of
    ``10 log(1 + e c) + log(1 − e)`` is highest at ``e = (10 c − 1)/(11 c)``, where steps by its slope alone leave the
    range."""
    none, other, c = np.zeros(11), np.r_[np.full(10, 0.4), -2000.0], np.expm1(0.4)
    e = (10.0 * c - 1.0) / (11.0 * c)
    whole, right = mixed_log_likelihood(none, none, other, *RULE)
    assert whole == pytest.approx(10.0 * np.log1p(e * c) + np.log1p(-e), abs=1e-6)
    assert right == pytest.approx(RIGHT)


@pytest.mark.parametrize("pairs", [1, 4, 30, 150])
def test_what_the_pairs_show_of_a_form_is_its_definition(pairs):
    """Against the sum over a lattice, for either form, with one pair or several to a set. Every integral is taken at
    a few nodes, so where the pairs allow two different answers the odds can be some tenths of a nat off."""
    rng, off = np.random.default_rng(pairs), []
    for _ in range(6 if pairs < 100 else 2):
        first, second, offset, price = _any_pairs(rng, pairs)
        distance, sets = rng.normal(0.0, 0.7, pairs), rng.integers(0, pairs, pairs)
        sets = np.unique(sets, return_inverse=True)[1]
        for form in _forms(*price):
            (fit,) = _weigh(first, second, offset, distance, form, sets=sets)
            want = _by_definition(first, second, offset, distance, *form, sets)
            off.append(abs(fit.log_odds - want.log_odds))
            assert (fit.right, fit.share) == pytest.approx((want.right, want.share), abs=0.01)
            assert fit.error == pytest.approx(want.error, rel=0.05, abs=0.03)
            assert fit.unevenness == pytest.approx(want.unevenness, rel=0.05, abs=0.1)
            assert fit.drift == pytest.approx(want.drift, rel=0.05, abs=0.01)
    assert np.median(off) < 0.01 and max(off) < 0.4, off


@pytest.mark.parametrize("fragments", [1.0, 30.0, 1e5])
@pytest.mark.parametrize("kilobases", [3.0, 20.0, 100.0])
def test_a_gene_whose_junctions_lie_far_apart_does_not_decide(kilobases, fragments):
    """RNA that thins out from its 3' end and false readings that rise with it, at 200 genes whose junctions lie 400
    bases apart. One gene more has a long exon, and all of its fragments at the junction nearer to the 3' end, as the
    drift has it. A steep slope costs the likelihood of one pair besides, and how far apart that pair lies is for no gene
    to set: with the longest exon of the annotation for its scale a drift would seem impossible, and what it explains be
    evidence for capture."""
    rng, n = np.random.default_rng(0), 200
    distance = rng.choice([-0.4, 0.4], n)
    price = np.where([distance > 0.0, distance < 0.0], CAP, 1.0)
    held = 1 + rng.poisson(300.0 * np.exp(rng.normal(size=n)))
    first = rng.binomial(held, expit(2.0 * distance + rng.normal(0.0, 0.3, n))).astype(float)
    found = []
    for gene in (0, 1):
        extra = np.full(gene, fragments)
        pairs = np.r_[first, extra], np.r_[held - first, 0.0 * extra]
        apart, readings = np.r_[distance, 0.0 * extra + kilobases], np.c_[price, np.ones((2, gene))]
        fits = _weigh(*pairs, np.zeros(n + gene), apart, *_forms(*readings))
        found.append(_together(*fits, n + gene).evidence)
    assert max(found) < 0.0 and abs(found[1] - found[0]) < 3.0, found


@pytest.mark.parametrize("pairs", [1, 3, 10])
def test_no_set_decides_by_a_slope_of_its_own(pairs):
    """The junctions of a gene lie apart, and one slope can fit its pairs alone. Both hypotheses choose from the same
    slopes, so that the bound on what one set can show holds beside them too: six to one for capture, three at every
    share and twice that for the two densities of the share."""
    found = []
    for seed in range(12):
        rng = np.random.default_rng(seed)
        distance = 0.5 * np.exp(rng.normal(0.0, 0.7, pairs))
        price = np.where(rng.random(pairs) < 0.5, [[CAP], [1.0]], [[1.0], [CAP]])
        ratio = np.log(price[0] / price[1]) + rng.normal(0.0, 0.3, pairs)
        first = rng.binomial(100_000, expit(ratio)).astype(float)
        fits = _weigh(
            first,
            1e5 - first,
            np.zeros(pairs),
            distance,
            *_forms(*price),
            sets=np.zeros(pairs, int),
        )
        found.append(_together(*fits, pairs).evidence)
    assert max(found) < np.log(6.0), found


@pytest.mark.parametrize("seed", [0, 3, 4])
def test_badly_described_genes_do_not_hide_a_drift(seed):
    """A tenth of the genes hold RNA that the annotation does not describe, and their pairs differ by anything. Coverage
    rises towards the 3' ends, and false readings rise with it. The slope is that of the other genes: pulled away by the
    tenth it would leave a part of the drift unexplained, which RNA and readings share, and which would be evidence for
    capture that grows with the number of genes."""
    rng, n = np.random.default_rng([seed, 1000, 5]), 1000
    sign = rng.choice([-1.0, 1.0], n)
    distance = sign * 0.15 * np.exp(rng.normal(0.0, 0.8, n))
    uneven = 0.25 * rng.normal(size=n)
    rise = 0.5 * 1.25 * np.array([distance, -distance])
    price = np.exp(np.clip(1.5 + rise + rng.normal(0.0, 0.15, (2, n)), 0.0, None))
    ratio = 1.25 * distance + uneven
    ratio += (rng.random(n) < 0.1) * rng.choice([-1.0, 1.0], n) * rng.uniform(1.0, 6.0, n)
    held = 1 + rng.poisson(100.0 * np.exp(rng.normal(size=n)))
    first = rng.binomial(held, expit(ratio)).astype(float)
    fits = _weigh(first, held - first, np.zeros(n), distance, *_forms(*price))
    assert _together(*fits, n).evidence < 1.0


def test_the_search_for_the_drift_ends_at_it(monkeypatch):
    """Whatever the counts, the distances and the unevenness are: a pair of a thousand million fragments that all lie at
    one junction, a deep pair three bases apart beside one that lies 20 kilobases apart, a deep pair of which Newton's
    steps alone would swing to and fro, pairs so far from what is expected of them that every split is certain on the
    way, and pairs drawn at random."""
    turns = []

    def counted(x):
        turns.append(None)
        assert len(turns) < 1000, "it goes on and on"
        return expit(x)

    monkeypatch.setattr(CEL, "expit", counted)
    rng = np.random.default_rng(0)
    cases = [
        ((1e9,), (1e9,), (0.0,), (0.4,), 1e-5),
        ((1e6, 0.0), (1e6, 1.0), (0.0, 0.0), (0.003, 20.0), 1e-3),
        ((4e8,), (4e8,), (6.0,), (-0.3,), 2e-6),
        ((50.0, 40.0), (50.0, 40.0), (-1000.0, -1000.0), (1.0, 2.0), 0.1),
    ]
    for _ in range(300):
        n = rng.integers(1, 20)
        held = np.ceil(10.0 ** rng.uniform(0.0, 9.0, n))
        one = np.where(rng.random(n) < 0.5, held, 0.0)
        first = np.where(rng.random(n) < 0.5, one, np.floor(held * rng.random(n)))
        distance = rng.normal(size=n) * 10.0 ** rng.uniform(-3.0, 2.0, n)
        root = 10.0 ** rng.uniform(-6.0, -0.01)
        cases.append((first, held, rng.normal(0.0, 3.0, n), distance, root))
    for *pairs, root in cases:
        turns.clear()
        first, held, expected, distance = (np.asarray(x, np.float64) for x in pairs)
        slope, known = CEL._drift(first, held, expected, distance, root)
        assert np.isfinite(slope) and 0.0 <= known < np.inf
        # the slope sought, to a thousandth of a log at the farthest pair
        off = slope - _slope(first, held - first, expected, distance, root)
        assert abs(off) * np.abs(distance).max() < 1e-3


@pytest.mark.parametrize("elsewhere", [0.0, 0.02])
def test_a_library_whose_fragments_lie_at_one_end_is_weighed(elsewhere):
    """A 3' tag library: of every two neighbouring junctions the one nearer to the 3' end holds all fragments, or all but
    a few. Pairs lie from ten bases to twenty thousand apart, so the slope that explains them is hundreds of logs a
    kilobase, and the farthest pairs expect more than a double can hold. The slope is found where its score is 0, every
    number stays finite, and the readings, which RNA does not follow, are no capture."""
    rng, n = np.random.default_rng(5), 800
    far = 10.0 ** rng.uniform(-2.0, 1.3, n)
    held = 1.0 + rng.poisson(40.0, n)
    away = rng.binomial(held.astype(int), elsewhere).astype(float)
    turned = rng.random(n) < 0.5
    first, second = np.where(turned, (held - away, away), (away, held - away))
    distance, offset = np.where(turned, far, -far), np.zeros(n)
    price = 100.0 ** rng.random((2, n))
    fits = _weigh(first, second, offset, distance, *_forms(*price), n_threads=2)
    for fit in fits:
        assert np.isfinite(tuple(fit)).all() and fit.log_odds < 1.0
    slopes = []
    for root in (0.01, 0.3, 0.9):
        slope, known = CEL._drift(first, held, offset, distance, root)
        slopes.append(slope)
        assert slope == pytest.approx(_slope(first, second, offset, distance, root), rel=1e-6)
        assert known >= 0.0
    if elsewhere == 0.0:
        assert max(slopes) * far.max() > 1000.0


def test_the_integral_is_found_where_many_pairs_fit_no_share():
    """In a tenth of 4,000 pairs one junction holds nothing and the other much, as where the annotation has a junction
    that this RNA does not use. The binomial then knows the share far too well: its window leaves out most of what the
    pairs allow. The sum over a dense lattice, by the compiled law, is what the fit has to find."""
    rng, n = np.random.default_rng(1), 4_000
    apart = rng.choice([-5.7, 0.0, 5.7], n, p=[0.1, 0.8, 0.1]) + rng.normal(0.0, 0.3, n)
    held = rng.geometric(1.0 / 60.0, n).astype(float)
    size = 4.0 / 0.3**2
    share = rng.beta(size * expit(0.7 * apart), size * expit(-0.7 * apart))
    first = rng.binomial(held.astype(int), share).astype(float)
    second, lost = held - first, rng.random(n) < 0.1
    first[lost], second[lost] = 0.0, 20.0 * second[lost]
    none, form = np.zeros(n), CEL._Form(np.zeros(n), apart, 0.0)
    (fit,) = _weigh(first, second, none, none, form, n_threads=8)
    each, (nodes, weights, _) = np.arange(n), RULE

    def lattice(low, high, m):
        return low + (high - low) * (np.arange(m) + 0.5) / m

    def law(s, b):
        size = 1.0 / s**2 - 1.0
        read, turned, alike = (
            split_log_likelihood(first, second, x * apart, size, each, n) for x in (b, -b, 0.0)
        )
        other = logsumexp([by_itself, by_itself, read, turned], axis=0) - np.log(4.0)
        return mixed_log_likelihood(read, alike, other, *RULE)

    own = [split_log_likelihood(first, second, none, 1.0 / u**2 - 1.0, each, n) for u in nodes]
    by_itself = logsumexp(np.array(own) + np.log(weights)[:, None], axis=0)
    b, s = lattice(0.7, 0.84, 40), lattice(0.11, 0.17, 30)
    log_like, right = np.moveaxis([[law(u, v) for v in b] for u in s], 2, 0)
    log_like += np.log(2.0 * b)
    weight = np.exp(log_like - logsumexp(log_like))
    assert max(weight[[0, -1]].sum(), weight[:, [0, -1]].sum()) < 1e-6
    assert fit.right == pytest.approx((weight * right).sum(), abs=1e-3)
    weight *= right / fit.right
    mean = (weight * b).sum()
    assert fit.share == pytest.approx(mean, abs=1e-3)
    assert fit.error == pytest.approx(np.sqrt((weight * (b - mean) ** 2).sum()), rel=0.05)


@pytest.mark.parametrize("pairs", [1, 30])
def test_which_junction_of_a_pair_comes_first_changes_nothing(pairs):
    rng = np.random.default_rng(pairs)
    for turned in (np.ones(pairs, bool), rng.random(pairs) < 0.5):
        first, second, offset, price = _any_pairs(rng, pairs)
        distance, swapped = rng.normal(0.0, 0.7, pairs), np.where(turned, price[::-1], price)
        before, after = (
            _weigh(*pair, *_forms(*prices))
            for prices, pair in (
                (price, (first, second, offset, distance)),
                (
                    swapped,
                    (
                        np.where(turned, second, first),
                        np.where(turned, first, second),
                        np.where(turned, -offset, offset),
                        np.where(turned, -distance, distance),
                    ),
                ),
            )
        )
        for one, other in zip(before, after, strict=True):
            assert tuple(one) == pytest.approx(tuple(other), rel=1e-6, abs=1e-7)


def test_the_response_moves_without_a_step(paired):
    """One library read at more and more of its depth, from no fragment to a hundred thousand a junction: as the pairs
    come to know the response, the chance and the shares leave what was expected and settle, by small steps alone. A
    pair that holds next to no fragment, as a multimapper leaves it, shows next to nothing."""
    lib, read = paired, []
    field = lib.field(4, highest=3.0)
    expected = lib.price(field) ** 0.4 * np.exp(np.random.default_rng(4).normal(0.0, 0.2, 400))
    for depth in np.geomspace(1e-5, 1e5, 60):
        fit = lib.fit(field, depth * expected)
        read.append((fit.chance, fit.alike, fit.followed, fit.part))
    assert read[0] == pytest.approx((0.5, ALIKE, FOLLOWED[0], PART), abs=5e-3)
    assert read[-1][0] > 0.99
    assert np.abs(np.diff(read, axis=0)).max() < 0.3


@pytest.mark.parametrize("depth", [0.1, 10.0, 1e3, 1e5])
def test_one_more_fragment_moves_the_response_by_little(paired, depth):
    """At any depth, on any of five junctions, and the deeper they are the less: by no more than twenty over their depth,
    and a fifth where they hold next to none. The boundaries are taken to show as much as the pairs do, the other way, so
    that the chance is about one half: there it moves furthest."""
    lib, field, rng = paired, paired.field(4, highest=3.0), np.random.default_rng(5)
    mass = lib.draw(lib.price(field) ** 0.2, 0.3, rng, depth)
    against = min(UNINFORMATIVE * np.exp(-lib.fit(field, mass).evidence), 1.0)
    before = dataclasses.astuple(lib.fit(field, mass, boundaries_raised=against))
    assert 0.2 < before[0] < 0.501
    for row in rng.choice(mass.size, 5, replace=False):
        more = mass.copy()
        more[row] += 1.0
        after = dataclasses.astuple(lib.fit(field, more, boundaries_raised=against))
        # the chance and how the RNA was captured
        assert np.abs(np.subtract(after, before)[:5]).max() < min(0.2, 20.0 / depth)


# --- the efficiencies as gDNA and RNA are captured ------------------------------------------------------------------


def _unchanged_but_capture(before: dict, result, others) -> None:
    """``result`` still holds what it did, and each of the others shares every array with it but those of capture."""
    capture = ("weight", "saturation", "efficiency_region", "efficiency_boundary")
    for name, value in before.items():
        np.testing.assert_array_equal(getattr(result, name), value)
        if name.removeprefix("gdna_capture_") not in capture:
            assert all(getattr(other, name) is getattr(result, name) for other in others)


def test_gdnas_efficiencies_are_its_readings_to_the_chance_of_capture(paired):
    """A chance of 1 is the result itself, one of 0 a library without capture, exactly, and between them every
    efficiency and the saturated level are those of the result to that power. A result without a reading stays as it
    is."""
    field = paired.field(9)
    result = paired.result(field, np.ones(paired.junctions.n_sj), weight=0.8)
    before = {f.name: np.copy(getattr(result, f.name)) for f in dataclasses.fields(result)}
    assert captured_as_gdna(result, CaptureResponse(1.0)) is result

    none = captured_as_gdna(result, CaptureResponse(0.0))
    assert none.gdna_capture_weight == 0.0 and none.gdna_capture_saturation == 1.0
    np.testing.assert_array_equal(none.gdna_capture_efficiency_region, 1.0)
    np.testing.assert_array_equal(none.gdna_capture_efficiency_boundary, 1.0)
    for numbers in itertools.product((0.0, 0.3, 1.0), repeat=3):
        response = CaptureResponse(*numbers)
        assert captured_as_gdna(none, response) is captured_as_rna(none, response) is none

    part = captured_as_gdna(result, CaptureResponse(0.3))
    assert part.gdna_capture_weight == pytest.approx(0.24)
    assert part.gdna_capture_saturation == pytest.approx(CAP**0.3)
    for name, gdna in zip(("region", "boundary"), field, strict=True):
        efficiency = getattr(part, f"gdna_capture_efficiency_{name}")
        np.testing.assert_allclose(np.log(efficiency), 0.3 * np.log(gdna), rtol=1e-9, atol=1e-12)
    _unchanged_but_capture(before, result, (none, part))


@pytest.mark.parametrize("alike", [1.0, 0.6, 0.0])
@pytest.mark.parametrize("followed", [0.0, 0.4, 1.0])
def test_rnas_efficiencies_are_those_of_the_two_forms_each_at_its_part(paired, followed, alike):
    """RNA captured as gDNA was: an uncaptured place stays uncaptured, one at the captured level stays there, and one
    between is pulled up by what RNA does not follow, most where it lies half way: by a quarter of the level's log if
    that is all. Above the level what is beyond it counts by the share. RNA captured in part has a share of every log.
    Of the two the mean is taken, on the scale of logs, the first at the part of the sets that follow. No place passes
    another, the saturated level is RNA's own, and the weight is gDNA's."""
    n, share = paired.regions.n_regions, 0.3
    read = np.exp(np.linspace(0.0, 1.5 * np.log(CAP), n))
    result = paired.result((read, read[:-1]), np.ones(paired.junctions.n_sj), weight=0.8)
    before = {f.name: np.copy(getattr(result, f.name)) for f in dataclasses.fields(result)}
    rna = captured_as_rna(result, CaptureResponse(0.5, alike, followed, 0.1, share))
    _unchanged_but_capture(before, result, (rna,))
    own = rna.gdna_capture_efficiency_region
    np.testing.assert_array_equal(rna.gdna_capture_efficiency_boundary, own[:-1])

    log_read = np.log(read)
    want = alike * pulled(log_read, followed) + (1.0 - alike) * share * log_read
    np.testing.assert_allclose(np.log(own), want, rtol=1e-12, atol=1e-12)
    if alike == 1.0:
        pull = np.interp([0.0, 0.5, 1.0, 1.5], log_read / np.log(CAP), np.log(own / read))
        expected = (1.0 - followed) * np.log(CAP) * np.array([0.0, 0.25, 0.0, -0.5])
        np.testing.assert_allclose(pull, expected, atol=1e-4)
    assert own[0] == 1.0 and np.all(np.diff(np.log(own)) >= -1e-12)
    level = np.exp((alike + (1.0 - alike) * share) * np.log(CAP))
    assert rna.gdna_capture_weight == 0.8
    assert rna.gdna_capture_saturation == pytest.approx(level, rel=1e-12)


def test_the_chance_of_capture_is_a_power_of_rnas_efficiencies_too(paired):
    """RNA's are made of gDNA's, which are raised to it, and so is the level that they are pulled towards."""
    result = paired.result(paired.field(9), np.ones(paired.junctions.n_sj))
    surely, perhaps = (
        captured_as_rna(captured_as_gdna(result, response), response)
        for response in (CaptureResponse(chance, 0.7, 0.4, 0.1, 0.3) for chance in (1.0, 0.25))
    )
    for name in ("saturation", "efficiency_region", "efficiency_boundary"):
        whole, quarter = (np.log(getattr(x, f"gdna_capture_{name}")) for x in (surely, perhaps))
        np.testing.assert_allclose(quarter, 0.25 * whole, rtol=1e-9, atol=1e-12)


def test_a_library_read_at_one_level_captures_rna_as_gdna(paired):
    """With a saturated level of 1 there is nothing to pull a reading towards: the result is RNA's as it is."""
    flat = np.ones(paired.regions.n_regions), np.ones(paired.regions.n_regions - 1)
    result = capture_result(
        paired.regions, flat[0], 1e-3, boundary=flat[1], saturation=1.0, weight=0.7
    )
    assert captured_as_rna(result, CaptureResponse(0.5, 0.2)) is result
