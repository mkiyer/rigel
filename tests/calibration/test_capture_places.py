"""Gate for ``native.CapturePlaces`` and ``native.PlaceEvidence``: the evidence for capture in the gDNA around an
object.

A capture probe acts on fragments, so the surroundings of an object carry information on it as far as one fragment can
reach and no further. The geometry is held to an enumeration of every fragment, and the likelihood, its gradient and the
posterior to the model's own definition written out with scipy. So is the evidence of an object's own fragments for its
capture. The joint inference over linked objects, ``native.chance_together``, is held to a sum over every state of a
few, and ``native.likeliest_share`` to the likelihood that it is to be the highest point of."""

from __future__ import annotations

import dataclasses
import functools
import itertools

import numpy as np
import pytest
from scipy.optimize import brentq
from scipy.special import gammaln, logsumexp
from scipy.stats import betabinom, binom

from rigel._solve_impl.testing import surroundings
from rigel.native import CapturePlaces, PlaceEvidence, chance_together, likeliest_share

# --- the geometry, by enumeration -------------------------------------------------------------------------------


@dataclasses.dataclass
class _Small:
    """A layout small enough to list every fragment of every object."""

    ref: np.ndarray
    start: np.ndarray
    end: np.ndarray
    target: np.ndarray
    fl: np.ndarray

    def places(self) -> CapturePlaces:
        return CapturePlaces(self.ref, self.start, self.end, self.target, self.fl)

    def around(self, value: np.ndarray) -> np.ndarray:
        """What the other objects' values come to on each object's own target bases."""
        return surroundings(self.ref, self.start, self.end, self.target, self.fl, value)

    def objects(self) -> list[list[tuple[int, int, float]]]:
        """Each object's fragments, regions then boundaries: (start, length, probability)."""
        lengths = [(w, p) for w, p in enumerate(self.fl) if p > 0.0]
        regions = [
            [(s, w, p) for w, p in lengths for s in range(a, b - w + 1)]
            for a, b in zip(self.start, self.end)
        ]
        cuts = np.flatnonzero(self.ref[1:] == self.ref[:-1])
        boundaries = [
            [(s, w, p) for w, p in lengths for s in range(self.end[r] - w + 1, self.end[r])]
            for r in cuts
        ]
        return regions + boundaries

    def reference(self) -> np.ndarray:
        cuts = np.flatnonzero(self.ref[1:] == self.ref[:-1])
        return np.concatenate([self.ref, self.ref[cuts]])


#: Bases of room each reference has on both sides in the enumeration: longer than any layout and fragment.
_ROOM = 400


def _small(seed: int) -> _Small:
    rng = np.random.default_rng(seed)
    n = int(rng.integers(2, 13))
    ref = np.sort(rng.integers(0, 2, n)).astype(np.int32)
    length = rng.integers(1, 25, n)
    end = np.cumsum(length)
    first = np.flatnonzero(np.diff(ref, prepend=-1))
    end = end - np.repeat((end - length)[first], np.diff(first, append=n))
    longest = int(rng.integers(3, 30))
    fl = np.concatenate([[0.0], rng.random(longest) * (rng.random(longest) < 0.7)])
    fl[longest] = 0.5
    return _Small(ref, end - length, end, rng.random(n) < 0.6, fl / fl.sum())


def _covers(lay: _Small) -> tuple[np.ndarray, list]:
    """Each object's chance of holding each target base, and its fragments' target bases as (probability, bases)."""
    refs = lay.reference()
    span = 3 * _ROOM
    mask = np.zeros(2 * span)
    for r in range(lay.ref.size):
        at = lay.ref[r] * span + _ROOM
        mask[at + lay.start[r] : at + lay.end[r]] = lay.target[r]
    cover, held = np.zeros((refs.size, mask.size)), []
    for o, fragments in enumerate(lay.objects()):
        total = sum(p for _, _, p in fragments)
        bases = []
        for s, w, p in fragments:
            at = refs[o] * span + _ROOM + s
            cover[o, at : at + w] += p / total * mask[at : at + w]
            bases.append((p / total, mask[at : at + w].sum()))
        held.append(bases)
    return cover, held


@pytest.mark.parametrize("seed", range(12))
def test_the_geometry_is_what_enumeration_gives(seed):
    """Every object's share of a bait, its slope, and what its surroundings show on its own target bases."""
    lay = _small(seed)
    places = lay.places()
    cover, held = _covers(lay)
    longest = np.flatnonzero(lay.fl).max()
    assert places.longest_fragment == longest
    for bait in (1.0, 2.0, 0.37 * longest + 1.0, float(longest)):
        share, slope = places.target_share(bait)
        want = [sum(p * min(m, bait) for p, m in h) / bait for h in held]
        full = [sum(p for p, m in h if m > bait) for h in held]
        np.testing.assert_allclose(share, want, atol=1e-13)
        np.testing.assert_allclose(slope, np.subtract(full, want) / bait, atol=1e-13)
    value = np.random.default_rng(seed).random(len(held))
    seen = np.zeros(len(held))
    for o in range(len(held)):
        if cover[o].sum() > 0.0:
            others = sum(value[j] * cover[j] for j in range(len(held)) if j != o)
            seen[o] = float(np.dot(cover[o], others)) / cover[o].sum()
    # every pair's overlap is kept in single precision
    np.testing.assert_allclose(lay.around(value), seen, atol=1e-6)


def test_nothing_reaches_past_a_shared_target_base():
    """One object's gDNA lies around exactly those objects whose fragments can hold a target base that its own can
    hold."""
    for seed in range(6):
        lay = _small(seed)
        cover, _ = _covers(lay)
        for j in range(cover.shape[0]):
            seen = lay.around(np.eye(cover.shape[0])[j]) > 0.0
            shares = (cover * cover[j]).sum(1) > 0.0
            shares[j] = False
            np.testing.assert_array_equal(seen, shares)


def test_the_genome_turned_over_has_the_same_surroundings():
    """The objects are taken a thousand regions or so at a time. A fragment may hold more than half as many short ones,
    so that what lies past one share's end lies past the next one's too. Read from the other end the shares begin
    elsewhere."""
    rng = np.random.default_rng(8)
    n, fl = 3000, np.eye(602)[601]
    target, value, end = rng.random(n) < 0.5, rng.random(2 * n - 1), np.arange(1, n + 1)

    def turned(each):
        return np.concatenate([each[:n][::-1], each[n:][::-1]])

    seen, back = (
        surroundings(np.zeros(n, np.int32), end - 1, end, on, fl, each)
        for on, each in ((target, value), (target[::-1], turned(value)))
    )
    assert np.all(seen[n:] > 0.0)
    np.testing.assert_allclose(turned(back), seen, rtol=1e-6)


@pytest.mark.parametrize("seed", range(12))
def test_a_region_and_its_end_touch_as_often_as_their_fragments_share_a_base(seed):
    """Every fragment that a target region holds whole, paired with every one that crosses its end. A region too short
    to hold any is one with its end, and off the target the chance is given as 0."""
    lay = _small(seed)
    lengths = [(w, p) for w, p in enumerate(lay.fl) if p > 0.0]
    want = np.where(lay.target, 1.0, 0.0)
    for r in np.flatnonzero(lay.target):
        inside = [(s + w, p) for w, p in lengths for s in range(lay.start[r], lay.end[r] - w + 1)]
        across = [(s, p) for w, p in lengths for s in range(lay.end[r] - w + 1, lay.end[r])]
        pairs = [(p * q, past > first) for past, p in inside for first, q in across]
        if pairs:
            want[r] = sum(p for p, shared in pairs if shared) / sum(p for p, _ in pairs)
    np.testing.assert_allclose(lay.places().touching(), want, atol=1e-13)


_LAYOUT = dict(
    ref_id=np.zeros(2, np.int32),
    start=np.array([0, 10]),
    end=np.array([10, 20]),
    target=np.array([True, False]),
    fl_pmf=np.array([0.0, 0.0, 1.0]),
)


@pytest.mark.parametrize(
    "change, message",
    [
        (dict(start=np.array([0, 11]), end=np.array([10, 20])), "tile"),
        (dict(start=np.array([0, 10]), end=np.array([10, 9])), "ends before"),
        (dict(fl_pmf=np.zeros(5)), "no fragment"),
        (dict(target=np.array([True])), "one entry a region"),
        (dict(n_threads=-1), "n_threads"),
    ],
)
def test_a_layout_that_is_none_is_refused(change, message):
    CapturePlaces(**_LAYOUT)
    with pytest.raises(ValueError, match=message):
        CapturePlaces(**(_LAYOUT | change))


@pytest.mark.parametrize("axis", range(4))
@pytest.mark.parametrize("bad", [np.nan, np.inf, -1.0, None])
def test_evidence_that_is_none_is_refused(axis, bad):
    """A count, mean, error or weight that is negative, not finite or missing (``None``) is refused by the reader's one
    way in, so no result can silently be NaN."""
    places = CapturePlaces(**_LAYOUT)
    arrays = [np.ones(3) for _ in range(4)]
    PlaceEvidence(places, *arrays, 0.1, 0.01)
    if bad is None:
        arrays[axis] = arrays[axis][:-1]
    else:
        arrays[axis][1] = bad
    with pytest.raises(ValueError, match="PlaceEvidence"):
        PlaceEvidence(places, *arrays, 0.1, 0.01)


@pytest.mark.parametrize("bad", [np.nan, np.inf, -1.0])
@pytest.mark.parametrize("which", ["scatter", "elsewhere"])
def test_a_scatter_or_a_chance_that_is_none_is_refused(which, bad):
    numbers = {"scatter": 0.1, "elsewhere": 0.01} | {which: bad}
    with pytest.raises(ValueError, match=which if which == "scatter" else "off the target"):
        PlaceEvidence(CapturePlaces(**_LAYOUT), *(np.ones(3) for _ in range(4)), **numbers)


# --- the likelihood and the posterior, against their definition --------------------------------------------------


@dataclasses.dataclass
class _Counts:
    """A layout of a few hundred regions with counts, errors and weights drawn at random over what a library holds."""

    layout: _Small
    k: np.ndarray
    mean: np.ndarray
    error: np.ndarray
    weight: np.ndarray
    n_threads: int = 1

    def places(self) -> CapturePlaces:
        lay = self.layout
        return CapturePlaces(lay.ref, lay.start, lay.end, lay.target, lay.fl, self.n_threads)

    def evidence(self, scatter: float) -> PlaceEvidence:
        return PlaceEvidence(
            self.places(), self.k, self.mean, self.error, self.weight, scatter, _OFF
        )


def _counts(seed: int, n: int = 300, n_threads: int = 1) -> _Counts:
    rng = np.random.default_rng(seed)
    length = rng.choice([1, 40, 90, 150, 300, 900, 2500], n)
    ref = np.sort(rng.integers(0, 3, n)).astype(np.int32)
    end = np.cumsum(length)
    fl = np.zeros(321)
    fl[[120, 180, 240, 320]] = 0.2, 0.3, 0.3, 0.2
    layout = _Small(ref, end - length, end, rng.random(n) < 0.5, fl)
    m = layout.reference().size
    mean = np.where(rng.random(m) < 0.1, 0.0, 10.0 ** rng.uniform(-4, 2, m))
    level = np.where(rng.random(m) < 0.5, 1.0, 10.0 ** rng.uniform(0, 3, m))
    k = rng.poisson(mean * level) * np.where(rng.random(m) < 0.3, rng.random(m), 1.0)
    error = np.where(rng.random(m) < 0.5, 0.0, 10.0 ** rng.uniform(-3, 1, m))
    return _Counts(layout, k, mean, error, rng.random(m), n_threads)


def _log_count(k, mean, extra):
    """A Poisson count whose mean is itself a Gamma of this mean and variance ``extra``."""
    if extra == 0.0:
        return k * np.log(mean) - mean - gammaln(k + 1.0)
    size = mean * mean / extra
    return (
        gammaln(k + size) - gammaln(size) - gammaln(k + 1.0)
        - size * np.log1p(extra / mean) + (k * np.log(extra / (mean + extra)) if k else 0.0)
    )  # fmt: skip


def _log_assigned(k, known, mean, extra):
    """The same for a count as the solve assigned it, of which ``known`` is the part that it measured. A count between
    two whole numbers is one of them, the higher as often as its fraction gives."""
    low, over = np.floor(k), k % 1.0
    chances = [(1.0 - over, low), (over, low + 1.0)]
    return np.logaddexp.reduce(
        [np.log(p) + _log_count(known * n, mean, extra) for p, n in chances if p > 0.0]
    )


def _log_mix(log_chance, seen):
    """``log Σ e^(log_chance + seen)``."""
    return np.logaddexp.reduce(np.add(log_chance, seen))


#: How often an object that can hold no target base is captured.
_OFF = 0.03


def _expected(c: _Counts, scatter: float, theta: np.ndarray, in_full: bool = False):
    """What the model predicts of each object that is expected to hold gDNA, before its own count is read: the object,
    the part of its count that is known (all of it if ``in_full``), the log chance of what surrounds it, the log chances
    of the three ways its gDNA came about, uncaptured, captured as what surrounds it is and captured by itself, and the
    law of its count in each."""
    X, V, common, q = np.exp(theta[0]), *theta[1:4]
    nu, phi = V * common, V * (1.0 - common)
    T = c.places().target_share(theta[5] * c.places().longest_fragment)[0]
    e = np.where(c.k > 0.0, c.error, 0.0)
    K, M0, MT, slip = (c.layout.around(c.weight * v) for v in (c.k, c.mean, c.mean * T, c.k * e))
    for i in np.flatnonzero(c.mean > 0.0):
        # the target's places do not show how often an object that can hold no target base is captured
        pi = theta[4] if T[i] > 0.0 else np.log(_OFF)
        bare = np.log1p(-np.exp(pi))
        # a count k known to a log error e weighs as the 1/(1/k + e²) fragments that leave the same one
        own, near = 1.0 if in_full else 1.0 / (1.0 + c.k[i] * e[i] ** 2), 1.0
        if K[i] > 0.0:
            near = 1.0 / (1.0 + slip[i] ** 2 / K[i])
        mu, Ks, B, Bt = own * c.mean[i], near * K[i], near * M0[i], near * MT[i]
        level, left, seen, ways = X, nu, 0.0, (bare, -np.inf, pi)
        if B > 0.0:
            captured = B + X * Bt
            as_they_are = (
                _log_count(Ks, B, scatter * B**2),
                _log_count(Ks, captured, scatter * B**2 + nu * (X * Bt) ** 2),
            )
            seen = _log_mix((bare, pi), as_they_are)
            clear, caught = np.array([bare, pi]) + np.array(as_they_are) - seen
            alike, apart = np.log(q), np.log1p(-q)
            ways = (np.logaddexp(alike + clear, apart + bare), alike + caught, apart + pi)
            # the level's peak in its log, the count discounted by the part of its scatter that is not counting
            counting = nu * captured / (captured + scatter * B**2)

            def slope(log_level):
                at = np.exp(log_level)
                return (1.0 - at / X) + counting * at * Bt * (Ks / (B + at * Bt) - 1.0)

            level = np.exp(brentq(slope, np.log(X) - 60.0, np.log(X) + 60.0, xtol=1e-14))
            left = nu / (1.0 + counting * Ks * (level * Bt / (B + level * Bt)) ** 2)
        # how much of a bait an object fills that can hold no target base is not known; and of the level of any object
        # captured by itself its mean alone is
        added = np.array([level, X]) * (T[i] or 1.0) * mu
        extra = scatter * mu**2 + np.array([left + phi, 1.0]) * added**2
        laws = [(mu, scatter * mu**2), *zip(mu + added, extra)]
        yield i, own, T[i] > 0.0, seen, ways, laws


def _gammas(laws, held, mu) -> tuple[list, list]:
    """Each captured mean's Gamma ``(shape, rate)``, a Poisson count of it later, in units of the uncaptured mean."""
    captured = [(m, m / extra) for m, extra in laws[1:]]
    return [m * by + k for (m, by), k in zip(captured, held)], [
        (by + 1.0) * mu for _, by in captured
    ]


def _defined(c: _Counts, scatter: float, theta: np.ndarray):
    """The model as it is stated: ``(log likelihood, chance, shape, rate)``, the last three with a row for an object
    captured as what surrounds it is and one for an object captured by itself."""
    total, chance = 0.0, np.zeros((2, c.k.size))
    shape, rate = np.ones((2, c.k.size)), np.ones((2, c.k.size))
    for i, own, on, seen, ways, laws in _expected(c, scatter, theta):
        own_seen = [_log_assigned(c.k[i], own, *law) for law in laws]
        if on:
            total += c.weight[i] * (seen + _log_mix(ways, own_seen))
        chance[:, i] = np.exp(np.add(ways, own_seen)[1:] - _log_mix(ways, own_seen))
        shape[:, i], rate[:, i] = _gammas(laws, [own * c.k[i]] * 2, own * c.mean[i])
    return total, chance, shape, rate


_EPS = float(np.finfo(np.float64).eps)
#: Points inside the numbers' range and, the last three, at its ends.
_THETAS = [
    np.array([np.log(x), v, common, q, np.log(pi), bait / 320.0])
    for x, v, common, q, pi, bait in (
        (500.0, 0.3, 0.6, 0.9, 0.4, 80.5),
        (30.0, 1e-4, 0.5, 0.999, 0.05, 7.3),
        (0.01, 0.9, 0.2, 0.5, 0.5, 1.5),
        (2000.0, 1.0, 1.0, 0.2, 0.9, 200.5),
        (200.0, 1.0, 0.0, _EPS, 0.3, 120.5),
        (12.0, 0.2, 0.0, 1.0 - _EPS, 1.0 - _EPS, 319.5),
    )
]


@pytest.mark.parametrize("theta", _THETAS)
@pytest.mark.parametrize("scatter", [0.0, 0.02, 2.0])
def test_the_likelihood_and_the_posterior_are_their_definition(theta, scatter):
    c = _counts(1)
    evidence = c.evidence(scatter)
    total, *defined = _defined(c, scatter, theta)
    assert evidence.loglik(theta)[0] == pytest.approx(total, rel=1e-6)
    got = evidence.posterior(theta)
    assert (defined[0] > 0.0).sum() > 200
    np.testing.assert_allclose(got[0], defined[0], atol=1e-6)
    np.testing.assert_allclose(got[1], defined[1], rtol=1e-6)
    np.testing.assert_allclose(got[2], defined[2], rtol=1e-6)


@pytest.mark.parametrize("method", ["loglik", "value", "posterior", "assigned_chance"])
def test_the_first_bait_requested_may_be_none(method):
    """No bait is shorter than one base, and none has been read yet when the first is requested."""
    c, theta = _counts(5), _THETAS[0].copy()
    values = []
    for bait in (1.0 / c.places().longest_fragment, 0.0):
        theta[5] = bait
        result = getattr(c.evidence(0.02), method)(theta)
        parts = result if isinstance(result, tuple) else (result,)
        values.append(np.concatenate([np.ravel(x) for x in parts]))
    np.testing.assert_array_equal(*values)


def test_a_chance_of_a_target_base_that_adds_to_no_sum_moves_no_other_object():
    """A fragment that crosses between two introns may hold an exon's base with a chance too small to add to a sum. The
    exon's gDNA then lies around that boundary, whose share of a bait is none, and nothing around the next one."""
    theta, fl = _THETAS[0], np.zeros(201)
    fl[[100, 150, 200]] = 0.5, 0.5, 1e-17
    lay = _Small(
        np.zeros(4, np.int32), np.array([0, 300, 460, 5000]), np.array([300, 460, 5000, 9000]),
        np.array([True, False, False, False]), fl,
    )  # fmt: skip
    k = np.array([40.0, 1.0, 9.0, 8.0, 30.0, 2.0, 3.0])
    c = _Counts(lay, k, np.array([2.0, 1.0, 9.0, 8.0, 1.0, 1.0, 1.0]), np.zeros(7), np.ones(7))
    share, around = c.places().target_share(1.0)[0], lay.around(c.mean)
    assert share[5] == share[6] == 0.0 and around[5] > 0.0 == around[6]
    _, *defined = _defined(c, 0.02, theta)
    for got, want in zip(c.evidence(0.02).posterior(theta), defined):
        np.testing.assert_allclose(got, want, rtol=1e-6)


#: The numbers' range where it has an end: the relative variance, the part in common, the agreement, the log share, the
#: bait.
_ENDS = {1: (0.0, 1.0), 2: (0.0, 1.0), 3: (0.0, 1.0), 4: (-np.inf, 0.0), 5: (0.0, 1.0)}


@pytest.mark.parametrize("theta", _THETAS)
@pytest.mark.parametrize("scatter", [0.0, 0.02, 2.0])
def test_the_gradient_is_the_likelihoods_slope(theta, scatter):
    """By differences on both sides, or at an end of a number's range by the side that lies within. The slope turns fast
    near an end, so a step is a ten-thousandth of the way there; the agreement and the share of places are kept a
    thousandth off theirs, where a step can still be distinguished from none."""
    theta = theta.copy()
    theta[3] = np.clip(theta[3], 1e-3, 1.0 - 1e-3)
    theta[4] = min(theta[4], -1e-3)
    evidence = _counts(2).evidence(scatter)
    value, gradient = evidence.loglik(theta)
    slope = []
    for j, e in enumerate(np.eye(theta.size)):
        low, high = _ENDS.get(j, (-np.inf, np.inf))
        room = min(theta[j] - low, high - theta[j], 1.0)
        if room > 0.0:
            h = 1e-4 * room
            up, down = (evidence.loglik(theta + i * h * e)[0] for i in (1, -1))
            slope.append((up - down) / (2.0 * h))
        else:
            h = 1e-7 if theta[j] == low else -1e-7
            one, two = (evidence.loglik(theta + i * h * e)[0] for i in (1, 2))
            slope.append((4.0 * one - 3.0 * value - two) / (2.0 * h))
    np.testing.assert_allclose(gradient, slope, rtol=1e-4, atol=1e-2)


@pytest.mark.parametrize("longest", [97, 98, 196])
def test_a_bait_of_one_base_can_grow_whatever_the_longest_fragment(longest):
    """The reader's fit starts at a bait of one base, written as a share of the longest fragment. 98 times a 98th rounds
    to just under one base, where a longer bait would seem to change nothing and the fit could never leave its start."""
    assert (longest * (1.0 / longest) < 1.0) == (longest != 97)
    fl = np.arange(longest + 1) >= longest / 3
    lay = _Small(
        np.zeros(3, np.int32), np.array([0, 1000, 1300]), np.array([1000, 1300, 2300]),
        np.array([False, True, False]), fl / fl.sum(),
    )  # fmt: skip
    count, mean = np.array([1.0, 40.0, 1.0, 20.0, 20.0]), np.array([1.0, 1.0, 1.0, 0.5, 0.5])
    evidence = _Counts(lay, count, mean, np.zeros(5), np.ones(5)).evidence(0.0)
    theta = np.array([3.0, 0.5, 0.5, 0.7, -1.0, 1.0 / longest])
    value, gradient = evidence.loglik(theta)
    step = np.array([0.0, 0.0, 0.0, 0.0, 0.0, 1e-7])
    assert gradient[5] < -1.0
    np.testing.assert_allclose(
        gradient[5], (evidence.loglik(theta + step)[0] - value) / 1e-7, rtol=1e-3
    )


def test_a_way_that_is_ruled_out_sets_no_scale():
    """With every place captured at one level and no exception, an object at the background is far likelier uncaptured
    than captured, by more than a double's exponent holds, and has no chance of being so. What is left still sums to 1,
    and the likelihood is finite."""
    lay = _Small(
        np.zeros(2, np.int32), np.array([0, 5000]), np.array([5000, 10000]), np.array([True, True]),
        np.eye(201)[200],
    )  # fmt: skip
    mean = np.array([4000.0, 4000.0, 200.0])
    c = _Counts(lay, mean, mean, np.zeros(3), np.ones(3))
    theta = np.array([np.log(12.0), _EPS, 0.5, 1.0, 0.0, 1.0])
    value, gradient = c.evidence(0.0).loglik(theta)
    assert np.isfinite(value) and np.isfinite(gradient).all()
    chance = c.evidence(0.0).posterior(theta)[0]
    np.testing.assert_allclose(chance.sum(axis=0), 1.0, rtol=1e-12)


def test_a_chance_too_small_for_a_double_still_weighs():
    """An exon and its edges hold half a million times what the background expects, whose own level varies four
    hundredfold. Such a level explains the edges better than capture does, by more than a double's exponent holds; the
    exon's own count supports its capture together with its surroundings by more still. Weighed as logs, the exon is
    captured."""
    fl = np.zeros(321)
    fl[[120, 180, 240, 320]] = 0.2, 0.3, 0.3, 0.2
    lay = _Small(
        np.zeros(3, np.int32), np.array([0, 5000, 5300]), np.array([5000, 5300, 10300]),
        np.array([False, True, False]), fl,
    )  # fmt: skip
    k = np.array([1.0, 12_000.0, 1.0, 25_000.0, 25_000.0])
    c = _Counts(lay, k, np.array([1.0, 0.0224, 1.0, 0.05, 0.05]), np.zeros(5), np.ones(5))
    theta = np.array([5.65, 1.0, 1.0, 0.9982, -1.41, 0.375])
    total, defined, *_ = _defined(c, 388.0, theta)
    assert defined[0, 1] > 0.99
    assert c.evidence(388.0).posterior(theta)[0][0, 1] == pytest.approx(defined[0, 1], rel=1e-6)
    assert c.evidence(388.0).loglik(theta)[0] == pytest.approx(total, rel=1e-9)


def test_a_count_the_solve_does_not_know_carries_no_information():
    """Raising one count fiftyfold moves its own posterior and those of the objects around it. At an error past every
    scale it moves neither: its own count is worth no fragment, and neither is the sum around each neighbour, of which
    it is a part."""
    c, theta = _counts(3), _THETAS[0]
    reads = (c.mean > 0.0) & (c.places().target_share(1.0)[0] > 0.0)
    one = np.arange(c.k.size) == np.flatnonzero(reads & (c.k > 5.0) & (c.weight > 0.5))[5]
    around = reads & (c.layout.around(one.astype(np.float64)) > 0.0)
    assert around.any()

    def moved(error: float) -> np.ndarray:
        e = np.where(one, error, 0.0)
        a, b = (
            dataclasses.replace(c, k=k, error=e).evidence(0.02).posterior(theta)
            for k in (c.k, np.where(one, 50.0 * c.k, c.k))
        )
        chance, shape, rate = (np.abs(x - y) for x, y in zip(a, b))
        return np.max([chance, shape / a[1], rate / a[2]], axis=(0, 1))[one | around]

    assert np.median(moved(0.0)) > 0.1
    assert moved(1e9).max() < 1e-6


@pytest.mark.parametrize("seed", [6, 7])
def test_a_count_is_worth_the_fragments_that_leave_its_error(seed):
    """What is known to lie on an object: its own count ``k`` at its log error ``e``, as the ``1/(1/k + e²)`` fragments
    that leave the same error, and what surrounds it alike at the mean error of those fragments."""
    c = _counts(seed)
    around, slip = (c.layout.around(c.weight * v) for v in (c.k, c.k * c.error))
    error = slip / np.where(around > 0.0, around, 1.0)
    known = c.k / (1.0 + c.k * c.error**2) + around / (1.0 + around * error**2)
    assert np.mean(known < 0.5 * (c.k + around)) > 0.1
    np.testing.assert_allclose(c.evidence(0.02).known_count(), known, rtol=1e-9)


@pytest.mark.parametrize("n_threads", [1, 3])
def test_the_same_gene_has_the_same_surroundings_wherever_it_lies(n_threads):
    """The reader's threads take a thousand regions or so at a time, and what surrounds an object does not end with the
    share that holds it. Here every tenth region starts another copy of one gene, and what is known is the same in all
    of them."""
    pieces = np.array([6000] + [300, 100] * 4 + [300])
    length, target = np.tile(pieces, 300), np.tile(pieces == 300, 300)
    end, n = np.cumsum(length), length.size
    fl = np.zeros(321)
    fl[[120, 180, 240, 320]] = 0.2, 0.3, 0.3, 0.2
    one = np.ones(2 * n - 1)
    known = PlaceEvidence(
        CapturePlaces(np.zeros(n, np.int32), end - length, end, target, fl, n_threads),
        one, one, 0.0 * one, one, 0.0, 0.0,
    ).known_count()  # fmt: skip
    # each region's and its left boundary's, a row a gene; the first and the last gene lack a neighbour
    each = np.stack([known[:n], np.r_[0.0, known[n:]]], axis=1).reshape(300, -1)[1:-1]
    assert each.max() > 2.0  # as much around an object as its own fragment
    np.testing.assert_allclose(each, np.broadcast_to(each[0], each.shape), rtol=1e-12)


@pytest.mark.parametrize("seed", range(3))
def test_the_counts_in_full_are_counts_without_an_error(seed):
    """One evidence object serves for the counts at what they are worth and for the counts in full, as they were
    assigned, in whichever order these are requested, at a bait that moves and one that stays. At an error past every
    scale what lies around an object is worth nothing, and in full all of it."""
    c = _counts(seed)
    c = dataclasses.replace(c, error=np.where(np.arange(c.k.size) % 5 == 0, 1e160, c.error))
    sure, evidence = (
        dataclasses.replace(c, error=np.zeros(c.k.size)).evidence(0.02),
        c.evidence(0.02),
    )
    for theta in (_THETAS[0], _THETAS[1], _THETAS[1] + 0.01 * np.eye(6)[0], _THETAS[0]):
        for in_full, other in ((True, sure), (False, c.evidence(0.02)), (True, sure)):
            value, gradient = evidence.loglik(theta, in_full)
            reference = other.loglik(theta)
            assert value == evidence.value(theta, in_full) == pytest.approx(reference[0], rel=1e-12)
            np.testing.assert_allclose(gradient, reference[1], rtol=1e-9)
        np.testing.assert_allclose(
            evidence.assigned_chance(theta), sure.posterior(theta)[0], rtol=1e-12, atol=1e-300
        )
    assert evidence.value(theta, True) != pytest.approx(evidence.value(theta), rel=1e-3)


def test_no_number_depends_on_the_threads():
    """A layout of several thousand regions, so that more than one thread has work, as many links between its regions,
    and a set of objects that is summed in parts."""
    out, theta = [], _THETAS[0]
    rng = np.random.default_rng(4)
    first = np.arange(1, 5000)
    second = first - rng.integers(1, 4, first.size) % first - 1
    log_odds, agree, many = (
        rng.normal(0.0, 3.0, 5000),
        rng.random(first.size),
        rng.normal(size=200_000),
    )
    for n_threads in (1, 4):
        c = _counts(4, n=4000, n_threads=n_threads)
        evidence = c.evidence(0.02)
        assert c.places().n_threads == n_threads
        out.append(
            (*evidence.loglik(theta), *evidence.loglik(theta, True), evidence.value(theta))
            + (*evidence.posterior(theta), evidence.assigned_chance(theta), evidence.known_count())
            + evidence.own_evidence(theta, *_columns(3, c.k.size, 0.02), 0.02, 0.1)
            + evidence.posterior_by_strands(theta, *_columns(3, c.k.size, 0.02), 0.02, 0.1)
            + (
                chance_together(log_odds, 0.2, first, second, agree, n_threads),
                c.places().touching(),
            )
            + (likeliest_share(many, np.abs(many), n_threads),)
        )
    for a, b in zip(*out):
        np.testing.assert_array_equal(a, b)


# --- the evidence of an object's own fragments, and the joint inference over linked objects ------------------------


def _columns(seed: int, n: int, sigma: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Unspliced fragments, those on the other column and the strand channel's error, or -1 where the strands are
    uninformative. An object's own error lies about that one with a standard deviation ``sigma``."""
    rng = np.random.default_rng(seed)
    total = rng.choice([0, 1, 2, 5, 30, 200, 1000], n)
    kappa = rng.choice([-1.0, 0.0 if sigma == 0.0 else 0.001, 0.01, 0.2], n)
    each = np.maximum(kappa, 0.0)
    if sigma > 0.0:
        one = kappa > 0.0
        size = each[one] * (1.0 - each[one]) / sigma**2 - 1.0
        each[one] = rng.beta(each[one] * size, (1.0 - each[one]) * size)
    gdna = rng.binomial(total, rng.random(n) ** 3)
    other = rng.binomial(gdna, 0.5) + rng.binomial(total - gdna, each)
    other = np.where(kappa < 0.0, np.minimum(other, total - other), other)
    return total.astype(float), other.astype(float), kappa


@functools.lru_cache(maxsize=None)
def _seen_with(own: float, other: float, kappa: float, sigma: float, share: float) -> np.ndarray:
    """``log P(own, other)`` for every number ``G`` of these fragments that may be gDNA. ``x`` of it lies on the other
    column, as likely as on this one. The rest is RNA, as many on the other column as its error there has them: a
    binomial's at ``kappa``, a beta-binomial's if that varies by ``sigma``, and any number at all where ``kappa`` is
    below 0. Where it is not, RNA of the other strand lies there at the chance ``share``, and then each number of the
    RNA is as likely as the next."""
    G, x = np.arange(own + other + 1.0)[:, None], np.arange(other + 1.0)
    rna, across = own + other - G, other - x
    seen = binom.logpmf(x, G, 0.5)
    if sigma > 0.0 and kappa > 0.0:
        size = kappa * (1.0 - kappa) / sigma**2 - 1.0
        seen = seen + betabinom.logpmf(across, rna, kappa * size, (1.0 - kappa) * size)
    elif kappa >= 0.0:
        seen = seen + binom.logpmf(across, rna, kappa)
    seen = logsumexp(np.where((x <= G) & (across <= rna), seen, -np.inf), axis=1)
    if share > 0.0 and kappa >= 0.0:
        any_split = _seen_with(own, other, -1.0, 0.0, 0.0) - np.log(rna[:, 0] + 1.0)
        seen = np.logaddexp(np.log1p(-share) + seen, np.log(share) + any_split)
    return seen


@pytest.mark.parametrize("theta", [_THETAS[i] for i in (0, 1, 3, 4)])
@pytest.mark.parametrize("scatter", [0.0, 0.02, 2.0])
@pytest.mark.parametrize("sigma, share", [(0.0, 0.0), (0.02, 0.0), (0.0, 0.3), (0.02, 0.004)])
def test_the_evidence_of_an_objects_own_fragments_is_its_definition(theta, scatter, sigma, share):
    """How much likelier the count assigned to it is under capture, or its strands, summed over every number of its
    fragments that may be gDNA and every way that these may lie on the two columns, whichever supports capture more; and
    the evidence of the strands by themselves beside it. With them goes the gDNA that the same sum leaves a captured
    object on average, and the standard error of its log."""
    c = _counts(2)
    total, other, kappa = _columns(3, c.k.size, sigma)
    T = c.places().target_share(theta[5] * c.places().longest_fragment)[0]
    added = np.exp(theta[0]) * T * c.mean
    laws = (
        (c.mean, scatter * c.mean**2),
        (c.mean + added, scatter * c.mean**2 + theta[1] * added**2),
    )
    want, alone, held, slip = (np.zeros(c.k.size) for _ in range(4))
    on = (T > 0.0) & (c.mean > 0.0)
    for i in np.flatnonzero(on):
        columns, G = (
            _seen_with(total[i] - other[i], other[i], kappa[i], sigma, share),
            np.arange(total[i] + 1.0),
        )
        by_count, strands = [], []
        for mean, extra in laws:
            each = [law[i] for law in (mean, extra)]
            by_count.append(_log_assigned(c.k[i], 1.0, *each))
            strands.append(columns + np.array([_log_count(g, *each) for g in G]))
        alone[i] = logsumexp(strands[1]) - logsumexp(strands[0])
        want[i] = max(by_count[1] - by_count[0], alone[i])
        chance = np.exp(strands[1] - logsumexp(strands[1]))
        held[i] = chance @ G
        slip[i] = np.sqrt(chance @ (G - held[i]) ** 2) / held[i] if held[i] > 0.0 else 0.0
    got, by_strands, gdna, error = c.evidence(scatter).own_evidence(
        theta, total, other, kappa, sigma, share
    )
    assert (want < -1.0).sum() > 20 and (want > 1.0).sum() > 20
    np.testing.assert_allclose(got, want, atol=0.05, rtol=0.001)
    np.testing.assert_allclose(by_strands, alone, atol=0.05, rtol=0.001)
    assert np.sum(got > by_strands + 1.0) > 20 and np.sum(got == by_strands) > 20
    assert np.any(held > 20.0) and np.any((held > 0.0) & (held < 1.0))
    np.testing.assert_allclose(gdna, held, atol=0.02, rtol=0.01)
    np.testing.assert_allclose(error, slip, atol=0.01, rtol=0.02)
    np.testing.assert_array_equal((got[~on], by_strands[~on], gdna[~on], error[~on]), 0.0)


@pytest.mark.parametrize("theta", [_THETAS[i] for i in (0, 1, 3)])
@pytest.mark.parametrize("scatter", [0.0, 0.02])
@pytest.mark.parametrize("sigma, share", [(0.0, 0.0), (0.02, 0.3)])
def test_the_posterior_by_strands_is_its_definition(theta, scatter, sigma, share):
    """What surrounds an object is read as ever, and its own strands stand in place of its count, whatever the error of
    that: in each of the two ways that it may be captured they are so likely, and leave so much gDNA."""
    c = _counts(2)
    total, other, kappa = _columns(3, c.k.size, sigma)
    want = np.array([np.zeros(c.k.size), *np.ones((5, c.k.size))]).reshape(3, 2, -1)
    for i, _, on, _, ways, laws in _expected(c, scatter, theta, in_full=True):
        if not on:
            continue
        columns = _seen_with(total[i] - other[i], other[i], kappa[i], sigma, share)
        G = np.arange(total[i] + 1.0)
        strands = [columns + np.array([_log_count(g, *law) for g in G]) for law in laws[1:]]
        values = np.add(ways[1:], [logsumexp(x) for x in strands])
        held = [np.exp(x - logsumexp(x)) @ G for x in strands]
        want[:, :, i] = np.exp(values - logsumexp(values)), *_gammas(laws, held, c.mean[i])
    got = c.evidence(scatter).posterior_by_strands(theta, total, other, kappa, sigma, share)
    assert np.sum(want[0].max(axis=0) > 0.9) > 20
    np.testing.assert_allclose(got[0], want[0], atol=0.02)
    np.testing.assert_allclose(got[1], want[1], atol=0.02, rtol=0.01)
    np.testing.assert_allclose(got[2], want[2], rtol=1e-6)


@pytest.mark.parametrize(
    "own, other, kappa, sigma",
    [(0, 1216, 0.01, 0.00315), (12, 286, 0.002, 0.00433), (821, 915, 3e-5, 3e-4)],
)
def test_strands_with_two_peaks_are_summed_over_both(own, other, kappa, sigma):
    """A strand error that differs from place to place may be large at one of them. So a deep object with most of its
    fragments on the other column holds little gDNA and much RNA of a large error, or next to nothing but gDNA, and what
    lies between is less likely than either."""
    c = dataclasses.replace(_counts(2), k=np.zeros(_counts(2).k.size))
    T = c.places().target_share(_THETAS[0][5] * c.places().longest_fragment)[0]
    added = np.exp(_THETAS[0][0]) * T * c.mean
    i = np.argmin(np.where((T > 0.0) & (c.mean > 0.0), np.abs(c.mean + added - 30.0), np.inf))
    variance = 0.02 * c.mean[i] ** 2 + np.array([0.0, _THETAS[0][1] * added[i] ** 2])
    G, columns = np.arange(own + other + 1.0), _seen_with(own, other, kappa, sigma, 0.0)
    without, captured = (
        columns + np.array([_log_count(g, mean, extra) for g in G])
        for mean, extra in zip((c.mean[i], c.mean[i] + added[i]), variance)
    )
    turns = np.diff(np.sign(np.diff(captured)))
    assert (turns > 0.0).any()  # a dip

    def each(value):
        return np.where(np.arange(c.k.size) == i, float(value), 0.0)

    log_odds, _, gdna, _ = c.evidence(0.02).own_evidence(
        _THETAS[0], each(own + other), each(other), np.full(c.k.size, kappa), sigma, 0.0
    )
    assert log_odds[i] == pytest.approx(logsumexp(captured) - logsumexp(without), abs=0.05)
    assert gdna[i] == pytest.approx(np.exp(captured - logsumexp(captured)) @ G, rel=0.01)


@pytest.mark.parametrize("kappa, sigma", [(-1.0, 0.0), (0.01, 0.0), (0.01, 0.005)])
def test_an_object_of_more_fragments_than_are_looked_up_is_summed_alike(kappa, sigma):
    """What the sums over an object's fragments look up reaches 65,536 of them, and past that it is computed. The
    evidence of an object of a few hundred more hardly differs."""
    c, theta = _counts(2), _THETAS[0]
    T = c.places().target_share(theta[5] * c.places().longest_fragment)[0]
    one = np.arange(c.k.size) == np.argmin(
        np.where((T > 0.0) & (c.mean > 0.0), np.abs(c.mean - 20.0), np.inf)
    )
    evidence = dataclasses.replace(c, k=c.mean).evidence(0.02)
    looked_up, computed = (
        [
            x[one][0]
            for x in evidence.own_evidence(
                theta,
                one * n,
                one * np.round(0.01 * n + 20.0),
                np.full(one.size, kappa),
                sigma,
                0.0,
            )
        ]
        for n in (65_300.0, 65_800.0)
    )
    assert looked_up[0] < -5.0
    np.testing.assert_allclose(computed, looked_up, rtol=0.01)


@pytest.mark.parametrize(
    "change",
    [
        dict(total=np.ones(2)),
        dict(other=np.array([0.0, 2.0, 0.0])),
        dict(other=np.array([0.0, -1.0, 0.0])),
        dict(total=np.array([1.0, np.nan, 1.0])),
        dict(total=np.array([1.0, np.inf, 1.0])),
        dict(total=np.array([1.0, 1.5, 1.0])),
        dict(total=np.full(3, 2.0), other=np.array([0.0, 0.5, 0.0])),
        dict(kappa=np.array([0.0, np.nextafter(0.5, 1.0), 0.0])),
        dict(kappa=np.array([0.0, np.nan, 0.0])),
        dict(sigma=-0.01),
        dict(sigma=np.nan),
        dict(kappa=np.array([0.01, 0.0, -1.0]), sigma=0.01),
        dict(kappa=np.array([0.01, 0.01, -1.0]), sigma=0.0995),
        dict(share=-0.01),
        dict(share=1.0),
        dict(share=np.nan),
    ],
)
def test_strands_that_are_none_are_refused(change):
    """A strand error that scatters about its mean by more than any share of that mean can is invalid, and so is a share
    of all the objects."""
    evidence = PlaceEvidence(CapturePlaces(**_LAYOUT), *(np.ones(3) for _ in range(4)), 0.1, 0.01)
    args = dict(total=np.ones(3), other=np.zeros(3), kappa=np.zeros(3), sigma=0.0, share=0.0)
    for method, shapes in (
        (evidence.own_evidence, [(3,)] * 4),
        (evidence.posterior_by_strands, [(2, 3)] * 3),
    ):
        for good in (
            {},
            dict(kappa=np.array([0.01, 0.01, -1.0]), sigma=0.0994),
            dict(kappa=np.array([0.5, 0.5, -1.0]), sigma=0.01),
            dict(share=0.99),
        ):
            out = method(_THETAS[0], **args | good)
            assert [x.shape for x in out] == shapes and np.all(np.isfinite(out))
        with pytest.raises(ValueError, match="strands"):
            method(_THETAS[0], **args | change)


def _in_every_state(log_odds, share, links) -> np.ndarray:
    """Each object's chance of capture, by the sum over every state of them all."""
    states = np.array(list(itertools.product([0, 1], repeat=len(log_odds))))
    prior = np.array([1.0 - share, share])
    weight = np.prod(prior[states], axis=1) * np.exp(states @ np.asarray(log_odds))
    for a, b, agree in links:
        one = (states[:, a] == states[:, b]) / prior[states[:, a]]
        weight = weight * (agree * one + (1.0 - agree))
    return weight @ states / weight.sum()


@pytest.mark.parametrize("seed", range(8))
def test_the_chances_of_linked_objects_are_the_sum_over_every_state(seed):
    """Ten objects and fifteen links in a drawn order. A link that joins two objects joined already closes a loop, and is
    as though it were not there."""
    rng = np.random.default_rng(seed)
    log_odds, share = rng.normal(0.0, 3.0, 10), rng.uniform(0.02, 0.9)
    first, second = np.array([rng.choice(10, 2, replace=False) for _ in range(15)]).T
    agree = rng.choice([0.0, 0.3, 0.9, 0.999, 1.0], 15)
    kept, joined = [], [{i} for i in range(10)]
    for a, b, each in zip(first, second, agree):
        if joined[a] is not joined[b]:
            joined[a] |= joined[b]
            for i in joined[b]:
                joined[i] = joined[a]
            kept.append((a, b, each))
    assert len(kept) < 10
    want = _in_every_state(log_odds, share, kept)
    got = chance_together(log_odds, share, first, second, agree)
    np.testing.assert_allclose(got, want, rtol=1e-10)
    a, b, each = (np.array(x) for x in zip(*kept[::-1]))
    np.testing.assert_allclose(chance_together(log_odds, share, b, a, each), want, rtol=1e-10)


def test_the_chance_of_an_object_without_a_link_rests_on_its_own_evidence():
    log_odds, none = np.array([-3.0, 0.0, 2.0]), np.zeros(0, np.int64)
    got = chance_together(log_odds, 0.2, none, none, np.zeros(0))
    np.testing.assert_allclose(got, 1.0 / (1.0 + 4.0 * np.exp(-log_odds)), rtol=1e-14)


def test_objects_that_are_captured_alike_for_sure_are_one():
    """A thousand objects in a row, each captured as the next one is: the chance of every one of them rests on the
    evidence of all, each counted once, however strong some of it is."""
    rng = np.random.default_rng(3)
    log_odds = rng.normal(0.0, 3.0, 1000)
    log_odds[[10, 500, 990]] = 900.0, -2000.0, 1e3
    log_odds[-1] += 1.5 - log_odds.sum()
    chain = np.arange(999)
    got = chance_together(log_odds, 0.2, chain, chain + 1, np.ones(999))
    np.testing.assert_allclose(got, 1.0 / (1.0 + 4.0 * np.exp(-1.5)), rtol=1e-9)


def test_a_long_chain_and_evidence_past_any_double_stay_numbers():
    """A hundred thousand objects in a row, none with evidence of its own but a few whose evidence is as strong as can
    be."""
    n = 100_000
    log_odds = np.zeros(n)
    log_odds[0], log_odds[n // 2], log_odds[-1] = 1e5, -1e5, 700.0
    chain = np.arange(n - 1)
    got = chance_together(log_odds, 0.1, chain, chain + 1, np.full(n - 1, 0.9))
    assert np.all((got >= 0.0) & (got <= 1.0))
    assert got[0] == 1.0 and got[n // 2] == 0.0 and got[-1] == 1.0
    assert got[1] > got[2] > got[3] > 0.1 > got[n // 2 + 1]
    assert got[n // 4] == pytest.approx(0.1, rel=1e-9)  # no evidence reaches so far


@pytest.mark.parametrize(
    "change",
    [
        dict(log_odds=np.array([0.0, np.nan, 0.0])),
        dict(log_odds=np.array([0.0, np.inf, 0.0])),
        dict(share=0.0),
        dict(share=1.0),
        dict(share=np.nan),
        dict(first=np.array([3])),
        dict(second=np.array([-1])),
        dict(second=np.array([1, 2])),
        dict(agree=np.array([1.0 + 1e-15])),
        dict(agree=np.array([-0.1])),
        dict(agree=np.array([np.nan])),
        dict(agree=np.zeros(2)),
    ],
)
def test_links_that_are_none_are_refused(change):
    args = dict(
        log_odds=np.zeros(3),
        share=0.2,
        first=np.array([0]),
        second=np.array([1]),
        agree=np.array([0.5]),
    )
    assert chance_together(**args).shape == (3,)
    with pytest.raises(ValueError, match="chance_together"):
        chance_together(**args | change)


# --- how many of a set follow the second of two laws --------------------------------------------------------------


@pytest.mark.parametrize("n", [0, 1, 40, 30_000])
@pytest.mark.parametrize("lean", [-6.0, 0.0, 3.0])
def test_the_likeliest_share_is_the_highest_point_of_its_likelihood(n, lean):
    """Objects with little evidence, much and as much as there can be, each counted as far as its weight, and besides
    them one certain to follow each law. No thread count moves a bit."""
    rng = np.random.default_rng(n)
    log_odds = np.where(rng.random(n) < 0.1, 0.0, rng.normal(lean, 4.0, n))
    log_odds[:4] = [1e5, -1e5, 800.0, -800.0][: log_odds[:4].size]
    weight = rng.random(n)

    def height(share):
        each = np.logaddexp(np.log1p(-share), np.log(share) + log_odds)
        return np.log(share) + np.log1p(-share) + (weight * each).sum()

    share = likeliest_share(log_odds, weight)
    assert 0.0 < share < 1.0
    step = 0.02 * min(share, 1.0 - share)
    assert height(share) > max(height(share - step), height(share + step))
    assert {likeliest_share(log_odds, weight, t) for t in (2, 5)} == {share}
    if n == 0:
        assert share == 0.5


def test_a_set_that_is_summed_in_parts_is_summed_whole():
    """A few hundred objects, each of them seven hundred times over, are those few hundred at that many times their
    weight."""
    rng = np.random.default_rng(0)
    log_odds, weight = rng.normal(0.5, 4.0, 300), rng.random(300)
    many = likeliest_share(np.tile(log_odds, 700), np.tile(weight, 700))
    assert many == pytest.approx(likeliest_share(log_odds, 700.0 * weight), rel=1e-12)


def test_a_share_needs_one_weight_an_object():
    with pytest.raises(ValueError, match="likeliest_share"):
        likeliest_share(np.zeros(3), np.zeros(2))
