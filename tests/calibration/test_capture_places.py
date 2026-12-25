"""Gate for ``native.CapturePlaces`` and ``native.PlaceEvidence``: what the gDNA around an object says of its capture.

A capture probe acts on fragments, so what an object's surroundings may say of it reaches as far as one fragment can and
no further. The geometry is held to an enumeration of every fragment, and the likelihood, its gradient and the posterior
to the model's own definition written out with scipy. So are what an object's own fragments say for its capture and
``native.chance_together``, what linked objects make of it, this one by a sum over every state of a few."""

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
from rigel.native import CapturePlaces, PlaceEvidence, chance_together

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
    """One object's gDNA is seen by exactly the objects whose fragments can hold a target base its own can hold."""
    for seed in range(6):
        lay = _small(seed)
        cover, _ = _covers(lay)
        for j in range(cover.shape[0]):
            seen = lay.around(np.eye(cover.shape[0])[j]) > 0.0
            shares = (cover * cover[j]).sum(1) > 0.0
            shares[j] = False
            np.testing.assert_array_equal(seen, shares)


@pytest.mark.parametrize("seed", range(12))
def test_a_region_and_its_end_touch_as_often_as_their_fragments_share_a_base(seed):
    """Every fragment that a target region holds whole, paired with every one that crosses its end. A region too short to
    hold any is one with its end, and off the target nothing is asked."""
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
    way in, so no answer can be a silent NaN."""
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


def _log_mix(log_chance, seen):
    """``log Σ e^(log_chance + seen)``."""
    return np.logaddexp.reduce(np.add(log_chance, seen))


#: How often an object that can hold no target base is captured.
_OFF = 0.03


def _defined(c: _Counts, scatter: float, theta: np.ndarray):
    """The model as it is stated: ``(log likelihood, chance, shape, rate)``, the last three with a row for an object
    captured as what surrounds it is and one for an object captured by itself."""
    X, V, common, q = np.exp(theta[0]), *theta[1:4]
    nu, phi = V * common, V * (1.0 - common)
    T = c.places().target_share(theta[5] * c.places().longest_fragment)[0]
    e = np.where(c.k > 0.0, c.error, 0.0)
    K, M0, MT, slip = (c.layout.around(c.weight * v) for v in (c.k, c.mean, c.mean * T, c.k * e))
    total, chance = 0.0, np.zeros((2, T.size))
    shape, rate = np.ones((2, T.size)), np.ones((2, T.size))
    for i in np.flatnonzero(c.mean > 0.0):
        # the target's places do not say how often an object that can hold no target base is captured
        pi = theta[4] if T[i] > 0.0 else np.log(_OFF)
        bare = np.log1p(-np.exp(pi))
        # a count k known to a log error e weighs as the 1/(1/k + e²) fragments that leave the same one
        own, near = 1.0 / (1.0 + c.k[i] * e[i] ** 2), 1.0
        if K[i] > 0.0:
            near = 1.0 / (1.0 + slip[i] ** 2 / K[i])
        k, mu, Ks, B, Bt = own * c.k[i], own * c.mean[i], near * K[i], near * M0[i], near * MT[i]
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
        m = mu + added
        own_seen = [_log_count(k, mu, scatter * mu**2), *map(_log_count, (k, k), m, extra)]
        if T[i] > 0.0:
            total += c.weight[i] * (seen + _log_mix(ways, own_seen))
        chance[:, i] = np.exp(np.add(ways, own_seen)[1:] - _log_mix(ways, own_seen))
        # the mean's Gamma, a Poisson count of it later, in units of the uncaptured mean
        shape[:, i], rate[:, i] = m * m / extra + k, (m / extra + 1.0) * mu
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


#: The numbers' range where it has an end: the relative variance, the part in common, the agreement, the log share, the
#: bait.
_ENDS = {1: (0.0, 1.0), 2: (0.0, 1.0), 3: (0.0, 1.0), 4: (-np.inf, 0.0), 5: (0.0, 1.0)}


@pytest.mark.parametrize("theta", _THETAS)
@pytest.mark.parametrize("scatter", [0.0, 0.02, 2.0])
def test_the_gradient_is_the_likelihoods_slope(theta, scatter):
    """By differences on both sides, or at an end of a number's range by the side that lies within. The slope turns fast
    near an end, so a step is a ten-thousandth of the way there; the agreement and the share of places are kept a
    thousandth off theirs, where a step can still be told from none."""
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
    exon's own count speaks for capture as its surroundings are by more still. Weighed as logs, the exon is captured."""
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


def test_a_count_the_solve_does_not_know_says_nothing():
    """Raising one count fiftyfold moves its own posterior and those of the objects around it. At an error past every
    scale it moves neither: its own count is worth no fragment, and it takes the same worth from the sum its neighbours
    see."""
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
    share that holds it. Here every tenth region starts another copy of one gene, and all of them know the same."""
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


def test_no_number_depends_on_the_threads():
    """A layout of several thousand regions, so that more than one thread has work."""
    out = []
    for n_threads in (1, 4):
        evidence = _counts(4, n=4000, n_threads=n_threads).evidence(0.02)
        value, gradient = evidence.loglik(_THETAS[0])
        out.append((value, gradient, *evidence.posterior(_THETAS[0])))
    for a, b in zip(*out):
        np.testing.assert_array_equal(a, b)


# --- what an object's own fragments say, and what linked objects make of it ---------------------------------------


def _columns(seed: int, n: int, sigma: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Unspliced fragments, those on the other column and the strand channel's error, or -1 where it says nothing. An
    object's own error lies about that one with a standard deviation ``sigma``."""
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
def _seen_with(own: float, other: float, kappa: float, sigma: float) -> np.ndarray:
    """``log P(own, other)`` for every number ``G`` of these fragments that may be gDNA. ``x`` of it lies on the other
    column, as likely as on this one. The rest is RNA, as many on the other column as its error there has them: a
    binomial's at ``kappa``, a beta-binomial's if that varies by ``sigma``, and any number at all where ``kappa`` is
    below 0."""
    G, x = np.arange(own + other + 1.0)[:, None], np.arange(other + 1.0)
    rna, across = own + other - G, other - x
    seen = binom.logpmf(x, G, 0.5)
    if sigma > 0.0 and kappa > 0.0:
        size = kappa * (1.0 - kappa) / sigma**2 - 1.0
        seen = seen + betabinom.logpmf(across, rna, kappa * size, (1.0 - kappa) * size)
    elif kappa >= 0.0:
        seen = seen + binom.logpmf(across, rna, kappa)
    return logsumexp(np.where((x <= G) & (across <= rna), seen, -np.inf), axis=1)


@pytest.mark.parametrize("theta", [_THETAS[i] for i in (0, 1, 3, 4)])
@pytest.mark.parametrize("scatter", [0.0, 0.02, 2.0])
@pytest.mark.parametrize("sigma", [0.0, 0.02])
def test_what_an_objects_own_fragments_say_is_its_definition(theta, scatter, sigma):
    """The count it is booked with is likelier by so much under capture; so are its strands, summed over every number of
    its fragments that may be gDNA and every way that these may lie on the two columns; and the one that says more for
    capture speaks. If it is captured, its efficiency is that of a Gamma place whose gDNA is what the same sum leaves,
    on average."""
    c = _counts(2)
    total, other, kappa = _columns(3, c.k.size, sigma)
    T = c.places().target_share(theta[5] * c.places().longest_fragment)[0]
    added = np.exp(theta[0]) * T * c.mean
    laws = (
        (c.mean, scatter * c.mean**2),
        (c.mean + added, scatter * c.mean**2 + theta[1] * added**2),
    )
    want, held = np.zeros(c.k.size), np.zeros(c.k.size)
    on = (T > 0.0) & (c.mean > 0.0)
    for i in np.flatnonzero(on):
        columns, G = (
            _seen_with(total[i] - other[i], other[i], kappa[i], sigma),
            np.arange(total[i] + 1.0),
        )
        booked, strands = [], []
        for mean, extra in laws:
            each = [law[i] for law in (mean, extra)]
            booked.append(_log_count(c.k[i], *each))
            strands.append(columns + np.array([_log_count(g, *each) for g in G]))
        want[i] = max(booked[1] - booked[0], logsumexp(strands[1]) - logsumexp(strands[0]))
        held[i] = np.exp(strands[1] - logsumexp(strands[1])) @ G
    got, shape, rate = c.evidence(scatter).own_evidence(theta, total, other, kappa, sigma)
    assert (want < -1.0).sum() > 20 and (want > 1.0).sum() > 20
    np.testing.assert_allclose(got, want, atol=0.05, rtol=0.001)
    by = laws[1][0][on] / laws[1][1][on]
    np.testing.assert_allclose(rate[on], (by + 1.0) * c.mean[on], rtol=1e-12)
    assert np.any(held[on] > 20.0) and np.any((held[on] > 0.0) & (held[on] < 1.0))
    np.testing.assert_allclose(shape[on] - laws[1][0][on] * by, held[on], atol=0.02, rtol=0.01)
    np.testing.assert_array_equal(
        (got[~on], shape[~on], rate[~on]), [[0.0], [1.0], [1.0]] * np.ones((~on).sum())
    )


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
    G, columns = np.arange(own + other + 1.0), _seen_with(own, other, kappa, sigma)
    without, captured = (
        columns + np.array([_log_count(g, mean, extra) for g in G])
        for mean, extra in zip((c.mean[i], c.mean[i] + added[i]), variance)
    )
    turns = np.diff(np.sign(np.diff(captured)))
    assert (turns > 0.0).any()  # a dip

    def each(value):
        return np.where(np.arange(c.k.size) == i, float(value), 0.0)

    says, shape, _ = c.evidence(0.02).own_evidence(
        _THETAS[0], each(own + other), each(other), np.full(c.k.size, kappa), sigma
    )
    assert says[i] == pytest.approx(logsumexp(captured) - logsumexp(without), abs=0.05)
    held = np.exp(captured - logsumexp(captured)) @ G
    mean = c.mean[i] + added[i]
    assert shape[i] - mean * mean / variance[1] == pytest.approx(held, rel=0.01)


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
        dict(kappa=np.array([0.0, 0.5, 0.0])),
        dict(kappa=np.array([0.0, np.nan, 0.0])),
        dict(sigma=-0.01),
        dict(sigma=np.nan),
        dict(kappa=np.array([0.01, 0.0, -1.0]), sigma=0.01),
        dict(kappa=np.array([0.01, 0.01, -1.0]), sigma=0.0995),
    ],
)
def test_strands_that_are_none_are_refused(change):
    """An error of the strand channel that lies about its mean by more than any share about that mean can is none."""
    evidence = PlaceEvidence(CapturePlaces(**_LAYOUT), *(np.ones(3) for _ in range(4)), 0.1, 0.01)
    args = dict(total=np.ones(3), other=np.zeros(3), kappa=np.zeros(3), sigma=0.0)
    for good in ({}, dict(kappa=np.array([0.01, 0.01, -1.0]), sigma=0.0994)):
        out = evidence.own_evidence(_THETAS[0], **args | good)
        assert [x.shape for x in out] == [(3,)] * 3 and np.all(np.isfinite(out))
    with pytest.raises(ValueError, match="own_evidence"):
        evidence.own_evidence(_THETAS[0], **args | change)


def _in_every_state(says, share, links) -> np.ndarray:
    """Each object's chance of capture, by the sum over every state of them all."""
    states = np.array(list(itertools.product([0, 1], repeat=len(says))))
    prior = np.array([1.0 - share, share])
    weight = np.prod(prior[states], axis=1) * np.exp(states @ np.asarray(says))
    for a, b, agree in links:
        one = (states[:, a] == states[:, b]) / prior[states[:, a]]
        weight = weight * (agree * one + (1.0 - agree))
    return weight @ states / weight.sum()


@pytest.mark.parametrize("seed", range(8))
def test_what_linked_objects_say_together_is_the_sum_over_every_state(seed):
    """Ten objects and fifteen links in a drawn order. A link that joins two objects joined already closes a loop, and is
    as though it were not there."""
    rng = np.random.default_rng(seed)
    says, share = rng.normal(0.0, 3.0, 10), rng.uniform(0.02, 0.9)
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
    want = _in_every_state(says, share, kept)
    got = chance_together(says, share, first, second, agree)
    np.testing.assert_allclose(got, want, rtol=1e-10)
    a, b, each = (np.array(x) for x in zip(*kept[::-1]))
    np.testing.assert_allclose(chance_together(says, share, b, a, each), want, rtol=1e-10)


def test_an_object_that_nothing_links_answers_for_itself():
    says, none = np.array([-3.0, 0.0, 2.0]), np.zeros(0, np.int64)
    got = chance_together(says, 0.2, none, none, np.zeros(0))
    np.testing.assert_allclose(got, 1.0 / (1.0 + 4.0 * np.exp(-says)), rtol=1e-14)


def test_objects_that_are_captured_alike_for_sure_are_one():
    """A thousand objects in a row, each captured as the next one is: every one of them hears all that the others say, and
    no more, however loud some are."""
    rng = np.random.default_rng(3)
    says = rng.normal(0.0, 3.0, 1000)
    says[[10, 500, 990]] = 900.0, -2000.0, 1e3
    says[-1] += 1.5 - says.sum()
    chain = np.arange(999)
    got = chance_together(says, 0.2, chain, chain + 1, np.ones(999))
    np.testing.assert_allclose(got, 1.0 / (1.0 + 4.0 * np.exp(-1.5)), rtol=1e-9)


def test_a_long_chain_and_words_past_any_double_stay_numbers():
    """A hundred thousand objects in a row, all of them silent but a few that are as sure as can be."""
    n = 100_000
    says = np.zeros(n)
    says[0], says[n // 2], says[-1] = 1e5, -1e5, 700.0
    chain = np.arange(n - 1)
    got = chance_together(says, 0.1, chain, chain + 1, np.full(n - 1, 0.9))
    assert np.all((got >= 0.0) & (got <= 1.0))
    assert got[0] == 1.0 and got[n // 2] == 0.0 and got[-1] == 1.0
    assert got[1] > got[2] > got[3] > 0.1 > got[n // 2 + 1]
    assert got[n // 4] == pytest.approx(0.1, rel=1e-9)  # out of everyone's hearing


@pytest.mark.parametrize(
    "change",
    [
        dict(says=np.array([0.0, np.nan, 0.0])),
        dict(says=np.array([0.0, np.inf, 0.0])),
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
        says=np.zeros(3),
        share=0.2,
        first=np.array([0]),
        second=np.array([1]),
        agree=np.array([0.5]),
    )
    assert chance_together(**args).shape == (3,)
    with pytest.raises(ValueError, match="chance_together"):
        chance_together(**args | change)
