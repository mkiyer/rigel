"""rigel.junction_fit — the genuine junctions' strand rate κ, fitted over the per-junction strand table.

In a stranded library an annotated junction is genuine RNA, whose reads fall on the minority strand at one rate; a splice
artifact (gDNA the aligner wrote as spliced), at ½; or reversed, at one less that rate. The fit maximises that three-class
binomial mixture over the rate and the class shares together, orients genuine vs reversed RNA by fitted junction support,
and compares the oriented mixture against both the unstranded null (½) and the symmetric (unoriented) mixture
(:func:`fit_junction_strand`). The rate is the ``Beta(1, 1)`` posterior mean over the reads the maximum credits to RNA.

Where the classes cannot be told apart one rate holds for every junction, from which each may differ (:func:`_common_rate`).

Whether the library keeps strands at all is as uncertain as those reads leave it. So κ is the mean of the rate's posterior
over both answers, ½ and that rate, and its error the standard deviation (:func:`strand_rate`). No read leaves κ = ½, a few
that agree leave it a little off ½ with a wide error, and many determine it. How far one place's rate lies from κ is read
off the same table (:func:`_correlation`). Every setting of the search is ``rigel.config.CONSTANTS.junction_fit``.

Read by :attr:`rigel.strand_model.StrandModel.junction_fit` and by ``summary.json``'s strand block. Gate:
``tests/test_strand_model.py``'s ``TestGenuineKappa`` and ``tests/test_junction_fit.py``.
"""

from dataclasses import dataclass

import numpy as np
from scipy.special import betaln, expit

from .config import CONSTANTS


@dataclass(frozen=True, slots=True)
class JunctionStrandFit:
    """The junctions' sense fraction κ with its ``error``, the mean and the standard deviation of its posterior
    (:func:`strand_rate`); whether one that keeps its strands is the likelier (``live``); and each class's share —
    genuine RNA, splice artifact, reversed — of the junctions and of their fragments (``None`` where the classes are not
    distinguished and one rate holds for every junction). ``scatter`` is the standard deviation, about κ, of one genuine
    junction's own sense fraction (:func:`_scatter`), or of any junction's where one rate holds for all, and ``None`` where
    no junction is read twice."""

    kappa: float
    error: float
    live: bool
    by_junction: tuple[float, float, float] | None = None
    by_fragment: tuple[float, float, float] | None = None
    scatter: float | None = None


def strand_rate(rate: float, reads: float, log_odds: float) -> tuple[float, float]:
    """κ and its error: the mean and the standard deviation of the sense fraction's posterior over two answers. The library
    keeps no strand, and the fraction is ½; or it keeps them, and the fraction is Beta with the mean ``rate`` that
    ``reads`` fragments leave under a flat prior. ``log_odds`` are the odds of the second at even odds beforehand."""
    kept, off = float(expit(log_odds)), rate - 0.5
    variance = kept * (rate * (1.0 - rate) / (reads + 3.0) + (1.0 - kept) * off * off)
    return 0.5 + kept * off, float(np.sqrt(variance))


def one_rate(n_sense: float, n_total: float) -> JunctionStrandFit:
    """The fit of ``n_sense`` sense fragments of ``n_total`` at one rate, whatever their junctions."""
    rate, log_odds = (n_sense + 1.0) / (n_total + 2.0), _log_bf_split(n_sense, n_total - n_sense)
    return JunctionStrandFit(*strand_rate(rate, n_total, log_odds), live=log_odds > 0.0)


def _binom_ll(k: float, n: float, p: float) -> float:
    """Binomial log-likelihood ``k·log(p) + (n − k)·log(1 − p)``, treating ``0·log(0) = 0``."""
    ll = 0.0
    if k > 0.0:
        ll += k * float(np.log(p))
    if n > k:
        ll += (n - k) * float(np.log1p(-p))
    return ll


def fit_junction_strand(n_sense, n_total) -> JunctionStrandFit:
    """Fit and orient the three-class junction mixture over the full per-junction table, and weigh the oriented mixture
    against both the unstranded null (½) and the unoriented symmetric mixture (``w_0 == w_2``).

    When every junction has depth 1, the three-class mixture is unidentifiable (``w_0·κ + w_1·½ + w_2·(1 − κ)`` fixes
    only one scalar rate), so the one-class binomial fit is used directly. Otherwise :func:`genuine_mixture` fits all
    junctions together, and classes 0 and 2 are swapped if fitted reversed junction support exceeds genuine support.

    The classes are told apart only where the oriented fit beats both ``Binomial(n, ½)`` and the symmetric mixture, has
    more genuine junctions than reversed ones, and finds a rate that is not weakly stranded
    (:func:`~rigel.strand_model.weakly_stranded`). Otherwise one rate holds for every junction (:func:`_common_rate`).
    Near ½ the classes merge. The scatter of genuine junctions that all have a small excess of one strand then also fits
    many artifacts beside a few junctions with a large excess, and that reading can overstate the excess several times.
    Artifacts, if there are any, make the common excess smaller, and the solve then reads too little gDNA. The causes of a
    junction's deviation from that rate are not distinguished either, so all of it is the scatter: with artifacts in it the
    strands count for less than they are worth, and without it a rate that does scatter would be taken as exact."""
    from .strand_model import weakly_stranded

    s = np.asarray(n_sense, dtype=np.float64)
    n = np.asarray(n_total, dtype=np.float64)
    keep = n > 0
    s, n = s[keep], n[keep]

    n_reads = float(n.sum())
    s_tot = float(s.sum())
    if not np.any(n >= 2.0):
        return one_rate(s_tot, n_reads)
    flip_init = s_tot > 0.5 * n_reads
    k = n - s if flip_init else s
    kn, cnt = np.unique(np.stack([k, n], axis=1), axis=0, return_counts=True)
    k_u, n_u, c_u = kn[:, 0], kn[:, 1], cnt.astype(np.float64)
    m_tot = float(c_u.sum())

    fit = genuine_mixture(k_u, n_u, c_u)

    m0 = float(c_u @ fit.responsibilities[0])
    m2 = float(c_u @ fit.responsibilities[2])
    if m2 > m0:
        flip = not flip_init
        shares = fit.shares[[2, 1, 0]]
        resp = fit.responsibilities[[2, 1, 0]]
        m_gen, m_rev = m2, m0
    else:
        flip = flip_init
        shares = fit.shares
        resp = fit.responsibilities
        m_gen, m_rev = m0, m2

    null_loglik = float(c_u @ (n_u * np.log(0.5)))
    n_share_params = max(int(np.count_nonzero(shares > CONSTANTS.junction_fit.kkt_slack)) - 1, 0)
    occam = 0.5 * float(np.log(n_reads)) + 0.5 * n_share_params * float(np.log(max(m_tot, 1.0)))
    binom_loglik = _binom_ll(s_tot, n_reads, s_tot / n_reads)
    rate = _sense_fraction(fit.minority, fit.reads, flip)
    log_odds = min(
        _log_bf_split(rate * (m + 2.0) - 1.0, (1.0 - rate) * (m + 2.0) - 1.0)
        for m in (fit.reads, n_reads)
    )
    oriented = (
        (fit.loglik - null_loglik) > occam
        or (binom_loglik - null_loglik) > 0.5 * float(np.log(n_reads))
    ) and (
        m_tot == 1.0
        or (
            (fit.loglik - _symmetric_mixture_loglik(k_u, n_u, c_u)) > 0.5 * float(np.log(m_tot))
            and _log_bf_split(m_gen, m_rev) > 0.0
        )
    )
    if not (oriented and log_odds > 0.0) or weakly_stranded(rate):
        return _common_rate(k_u, n_u, c_u, flip_init)

    fragments = resp @ (c_u * n_u)
    kappa, error = strand_rate(rate, fit.reads, log_odds)
    return JunctionStrandFit(
        kappa=kappa,
        error=error,
        live=True,
        by_junction=tuple(float(x) for x in shares),
        by_fragment=tuple(float(x) for x in fragments / fragments.sum()),
        scatter=_scatter(fit.kappa, *_correlation(k_u, n_u, c_u, fit.kappa, fit.shares), m_tot),
    )


def _common_rate(k: np.ndarray, n: np.ndarray, c: np.ndarray, flip: bool) -> JunctionStrandFit:
    """The fit of one rate for every junction, from which each differs by its own scatter: ``c`` junctions have ``k`` of
    ``n`` reads on the minority side, which is the sense side unless ``flip``.

    Where junctions scatter, the reads of one are no independent draws from the library's rate: ``n`` of them tell as much
    of it as ``n / (1 + (n − 1)·ρ)`` would that were (ρ the correlation of two of them), at most ``1/ρ`` however deep the
    junction. The rate is the mean over the reads weighed so, and what they are worth together is what is known of it. So
    no deep junction sets the rate of a library whose junctions disagree. The rate and ρ are found in turn."""
    constants = CONSTANTS.junction_fit
    alone, m = np.array([1.0, 0.0, 0.0]), float(c.sum())
    rate, worth, correlation = 0.5, n, None
    for _ in range(constants.newton_steps):
        was, reads = rate, float(c @ worth)
        rate = (float(c @ (worth * k / n)) + 1.0) / (reads + 2.0)
        if correlation is not None and abs(rate - was) <= constants.rate_tolerance:
            break
        correlation = _correlation(k, n, c, rate, alone, correlation)
        shared = _supported(*correlation, m)
        worth = n / (1.0 + (n - 1.0) * shared)
    log_odds = _log_bf_split(rate * (reads + 2.0) - 1.0, (1.0 - rate) * (reads + 2.0) - 1.0)
    kappa, error = strand_rate(1.0 - rate if flip else rate, reads, log_odds)
    return JunctionStrandFit(
        kappa, error, live=log_odds > 0.0, scatter=_scatter(rate, *correlation, m)
    )


def _correlation(
    k: np.ndarray,
    n: np.ndarray,
    c: np.ndarray,
    kappa: float,
    shares: np.ndarray,
    last: tuple[float, float] | None = None,
) -> tuple[float, float]:
    """How alike the reads of one genuine junction are, ρ, and what it gains over none in log likelihood.

    A junction's rate is Beta with mean κ and intra-class correlation ρ, so a genuine junction's minority reads are
    beta-binomial, and a reversed one's majority reads are. κ and the class shares are given. ρ is at its maximum
    likelihood. The search is κ's: a scan over log ρ, or the neighbourhood of the ``last`` one found, then Brent's method
    in its best cell. It starts at one part in all the reads, where the scatter would widen no junction's count by more
    than its own counting does."""
    from scipy.optimize import minimize_scalar

    constants = CONSTANTS.junction_fit
    used = np.flatnonzero(shares > 0.0)
    log_shares, sides = np.log(shares[used])[:, None], {0: (k, n - k), 2: (n - k, k)}
    artifact = n * np.log(0.5)

    def loglik(genuine_like) -> float:
        rows = log_shares + np.stack(
            [artifact if j == 1 else genuine_like(*sides[j]) for j in used.tolist()]
        )
        top = rows.max(axis=0)
        return float(c @ (top + np.log(np.exp(rows - top).sum(axis=0))))

    def scattered(log_rho: float) -> float:
        size = np.expm1(-log_rho)
        a, b = kappa * size, (1.0 - kappa) * size
        whole = betaln(a, b)
        return loglik(lambda x, y: betaln(x + a, y + b) - whole)

    grid = np.linspace(-float(np.log(c @ n)), 0.0, constants.kappa_scan_points)[:-1]
    if last is not None:
        i = int(np.searchsorted(grid, np.log(last[0])))
        grid = grid[max(i - 2, 0) : i + 2]
    scanned = [scattered(x) for x in grid]
    i = int(np.argmax(scanned))
    found = minimize_scalar(
        lambda x: -scattered(x),
        bounds=(grid[max(i - 1, 0)], grid[min(i + 1, grid.size - 1)]),
        method="bounded",
        options={"xatol": constants.kappa_tolerance},
    )
    log_rho, best = (
        (float(found.x), -float(found.fun)) if -found.fun >= scanned[i] else (grid[i], scanned[i])
    )
    alike = loglik(lambda x, y: x * np.log(kappa) + y * np.log1p(-kappa))
    return float(np.exp(log_rho)), best - alike


def _supported(rho: float, gain: float, junctions: float) -> float:
    """ρ as the junctions support it: the mean over a library whose junctions scatter so and one whose junctions do not, at
    the odds of its gain in log likelihood less Schwarz's price of the one number, half the log of the junctions."""
    return rho * float(expit(gain - 0.5 * np.log(junctions)))


def _scatter(rate: float, rho: float, gain: float, junctions: float) -> float:
    """How far the rate of one junction lies from the library's, as a standard deviation, at the correlation its reads
    support."""
    return float(np.sqrt(rate * (1.0 - rate) * _supported(rho, gain, junctions)))


def _sense_fraction(minority: float, reads: float, flip: bool) -> float:
    """The rate from the RNA classes' expected minority reads and reads: their ``Beta(1, 1)`` posterior mean, turned back to
    the sense side when the table was oriented by flipping it."""
    kappa = (minority + 1.0) / (reads + 2.0)
    return 1.0 - kappa if flip else kappa


def _log_bf_split(pos: float, neg: float) -> float:
    """Log Bayes factor of a free Binomial rate under ``Beta(1, 1)`` against ½ on support ``(pos, neg)``: the log odds that
    a library with that many fragments on either strand keeps its strands, at even odds beforehand. For a large total
    ``N`` it is about ``½·[z² − ln(2N/π)]``, ``z`` how far the split lies from ½ in standard errors. So a sampling
    fluctuation of an unstranded library is not read as a protocol. 0 on no fragment."""
    total = pos + neg
    if not total > 0.0:
        return 0.0
    return float(total * np.log(2.0) + betaln(pos + 1.0, neg + 1.0))


def _symmetric_mixture_loglik(k: np.ndarray, n: np.ndarray, c: np.ndarray) -> float:
    """Maximum log-likelihood of the unoriented symmetric three-class mixture (``w_0 == w_2``): junctions may be
    stranded at rate κ or 1 − κ with equal orientation shares, or splice artifacts at ½."""
    from scipy.optimize import brentq, minimize_scalar

    constants = CONSTANTS.junction_fit
    margin = constants.edge_margin

    def profile(u: float) -> float:
        kappa = 0.5 / (1.0 + float(np.exp(-u)))
        lp = _class_log_likelihoods(k, n, kappa)
        top = lp.max(axis=0)
        f = np.exp(lp - top)
        f_str = 0.5 * (f[0] + f[2])
        f_art = f[1]
        with np.errstate(divide="ignore", invalid="ignore", over="ignore", under="ignore"):
            v_art = float(c @ np.log(f_art))
            v_str = float(c @ np.log(f_str))
            best = max(
                v_art if np.isfinite(v_art) else -np.inf,
                v_str if np.isfinite(v_str) else -np.inf,
            )
            dd = f_str - f_art

            def slope(t: float) -> float:
                return float(c @ (dd / (t * f_str + (1.0 - t) * f_art)))

            s_lo, s_hi = slope(margin), slope(1.0 - margin)
            if np.isfinite(s_lo) and np.isfinite(s_hi) and s_lo > 0.0 > s_hi:
                t = brentq(slope, margin, 1.0 - margin, xtol=margin)
                v_mid = float(c @ np.log(t * f_str + (1.0 - t) * f_art))
                if np.isfinite(v_mid):
                    best = max(best, v_mid)
        return best + float(c @ top)

    floor = constants.kappa_floor
    end = float(np.log((0.5 - floor) / floor))
    grid = np.linspace(-end, end, constants.kappa_scan_points)
    scanned = [profile(u) for u in grid]
    i = int(np.argmax(scanned))
    found = minimize_scalar(
        lambda u: -profile(u),
        bounds=(grid[max(i - 1, 0)], grid[min(i + 1, grid.size - 1)]),
        method="bounded",
        options={"xatol": constants.kappa_tolerance},
    )
    return max(-float(found.fun), scanned[i])


def _class_log_likelihoods(k: np.ndarray, n: np.ndarray, kappa: float) -> np.ndarray:
    """Each junction group's log-likelihood (3, G) under genuine RNA (minority rate κ), a splice artifact (½) and a
    reversed junction (1 − κ), up to the binomial coefficient, which no class changes."""
    return np.stack(
        [
            k * np.log(kappa) + (n - k) * np.log1p(-kappa),
            n * np.log(0.5),
            k * np.log1p(-kappa) + (n - k) * np.log(kappa),
        ]
    )


@dataclass(frozen=True, slots=True)
class MixtureFit:
    """The three-class mixture at its maximum (:func:`genuine_mixture`): the genuine class's minority rate κ, the class
    shares, each junction group's class responsibilities ``(3, G)``, the RNA classes' expected minority reads and
    reads, and the log-likelihood."""

    kappa: float
    shares: np.ndarray
    responsibilities: np.ndarray
    minority: float
    reads: float
    loglik: float


def genuine_mixture(k: np.ndarray, n: np.ndarray, c: np.ndarray) -> MixtureFit:
    """The three-class binomial mixture's maximum likelihood. Junction group g (``c_g`` junctions with ``k_g`` of
    ``n_g`` reads on the minority side) is genuine RNA (rate κ), a splice artifact (½) or reversed (1 − κ). The class
    shares are solved exactly at each κ (:func:`_class_shares`), and κ maximises that profile by a scan over
    ``u = log(κ/(½ − κ))`` and Brent's method in its best cell: bounded work, where EM slows without bound as κ nears ½
    (the classes merge) and can stop at a saddle."""
    from scipy.optimize import minimize_scalar

    constants = CONSTANTS.junction_fit

    def profile(u):
        kappa = 0.5 / (1.0 + float(np.exp(-u)))
        lp = _class_log_likelihoods(k, n, kappa)
        top = lp.max(axis=0)
        f = np.exp(lp - top)
        value, shares = _class_shares(f, c)
        return value + float(c @ top), shares, f

    floor = constants.kappa_floor
    end = float(np.log((0.5 - floor) / floor))
    grid = np.linspace(-end, end, constants.kappa_scan_points)
    scanned = [profile(u)[0] for u in grid]
    i = int(np.argmax(scanned))
    found = minimize_scalar(
        lambda u: -profile(u)[0],
        bounds=(grid[max(i - 1, 0)], grid[min(i + 1, grid.size - 1)]),
        method="bounded",
        options={"xatol": constants.kappa_tolerance},
    )
    u = float(found.x) if -found.fun >= scanned[i] else float(grid[i])
    loglik, shares, f = profile(u)
    with np.errstate(divide="ignore", invalid="ignore"):
        resp = shares[:, None] * f / (shares @ f)
    minority = float(c @ (resp[0] * k + resp[2] * (n - k)))
    reads = float(c @ ((resp[0] + resp[2]) * n))
    return MixtureFit(0.5 / (1.0 + float(np.exp(-u))), shares, resp, minority, reads, loglik)


def _class_shares(f: np.ndarray, c: np.ndarray) -> tuple[float, np.ndarray]:
    """``max_w Σ_g c_g·log(Σ_k w_k f_kg)`` over the 3-simplex, and the maximising shares. The objective is concave in
    ``w``, so the KKT conditions are necessary and sufficient: at the maximum ``Σ_g c_g f_kg/(w·f)_g`` equals ``Σc`` for
    every share in use and is at most ``Σc`` for every share at 0. A vertex, then an edge, that meets them is the
    maximum (:func:`_boundary_candidates`); only an interior maximum needs the log-barrier ascent
    (:func:`_interior_maximum`). ``f`` is (3, G), each column scaled by its own constant (which only shifts the
    objective). A candidate on which some junction has no probability scores −∞, so the arithmetic warnings it raises
    are suppressed, never acted on."""
    constants = CONSTANTS.junction_fit
    with np.errstate(divide="ignore", invalid="ignore", over="ignore", under="ignore"):

        def value(w):
            return float(c @ np.log(w @ f))

        total = float(c.sum())
        slack = constants.kkt_slack * total
        candidates = []
        for w, unused in _boundary_candidates(f, c, constants):
            mult = f @ (c / (w @ f))
            if np.all(np.isfinite(mult[unused])) and np.all(mult[unused] <= total + slack):
                return value(w), w
            candidates.append(w)
        interior = _interior_maximum(f, c, value, constants)
        if np.all(np.isfinite(interior)) and np.all(interior >= 0.0):
            candidates.append(interior)

        def score(w):
            v = value(w)
            return v if np.isfinite(v) else -np.inf

        best = max(candidates, key=score)
        return value(best), best


def _boundary_candidates(f: np.ndarray, c: np.ndarray, constants):
    """The simplex's boundary maxima, in the order they are tried: each vertex, then on each edge
    ``t·e_a + (1 − t)·e_b`` whose slope changes sign the root-found maximum, each with the shares it leaves at 0."""
    from scipy.optimize import brentq

    for k in range(3):
        yield np.eye(3)[k], [j for j in range(3) if j != k]
    margin = constants.edge_margin
    for a_, b_, third in ((0, 1, 2), (0, 2, 1), (1, 2, 0)):
        dd = f[a_] - f[b_]

        def edge_slope(t, dd=dd, a_=a_, b_=b_):
            return float(c @ (dd / (t * f[a_] + (1.0 - t) * f[b_])))

        s_lo, s_hi = edge_slope(margin), edge_slope(1.0 - margin)
        if np.isfinite(s_lo) and np.isfinite(s_hi) and s_lo > 0.0 > s_hi:
            t = brentq(edge_slope, margin, 1.0 - margin, xtol=margin)
            e = np.zeros(3)
            e[a_], e[b_] = t, 1.0 - t
            yield e, [third]


def _interior_maximum(f: np.ndarray, c: np.ndarray, value, constants) -> np.ndarray:
    """The interior maximum by a log-barrier ascent over the free coordinates ``(w0, w1)``, ``w2 = 1 − w0 − w1``:
    Newton's method on the barrier objective, kept strictly inside, the barrier's weight shrinking stage by stage.
    Stops cleanly if any share approaches the float64 square-reciprocal overflow limit or a Newton step is singular
    or non-finite, leaving boundary/edge candidates in :func:`_class_shares` to win."""
    total = float(c.sum())
    w_floor = float(np.sqrt(np.finfo(np.float64).tiny)) / float(np.finfo(np.float64).eps)
    d = f[:2] - f[2]
    w = np.full(3, 1.0 / 3.0)
    mu = constants.barrier_start * total
    while True:

        def phi(v, mu=mu):
            return value(v) + mu * float(np.log(v).sum())

        for _ in range(constants.newton_steps):
            if not (np.all(np.isfinite(w)) and np.all(w >= w_floor)):
                break
            m = w @ f
            q = d / m
            g = q @ c + mu * (1.0 / w[:2] - 1.0 / w[2])
            h = -(q * c) @ q.T - mu * (np.diag(1.0 / w[:2] ** 2) + 1.0 / w[2] ** 2)
            if not (np.all(np.isfinite(g)) and np.all(np.isfinite(h))):
                break
            try:
                step = -np.linalg.solve(h, g)
            except np.linalg.LinAlgError:
                break
            if not np.all(np.isfinite(step)):
                break
            dw = np.array([step[0], step[1], -step[0] - step[1]])
            shrink = dw < 0.0
            if shrink.any():
                headroom = np.maximum(w[shrink] - w_floor, 0.0)
                t = min(
                    1.0,
                    constants.boundary_fraction * float(np.min(headroom / (-dw[shrink]))),
                )
            else:
                t = 1.0
            if not np.isfinite(t) or t <= constants.line_search_floor:
                break
            now = phi(w)
            if not np.isfinite(now):
                break
            while t > constants.line_search_floor:
                cand = w + t * dw
                if np.all(cand >= w_floor):
                    cand_val = phi(cand)
                    if np.isfinite(cand_val) and cand_val >= now:
                        w = cand
                        break
                t *= constants.line_search_shrink
            else:
                break
            if abs(float(g @ step)) * t < constants.newton_tolerance * max(1.0, abs(now)):
                break
        if mu <= constants.barrier_floor:
            break
        mu = max(mu * constants.barrier_shrink, constants.barrier_floor)
    return w
