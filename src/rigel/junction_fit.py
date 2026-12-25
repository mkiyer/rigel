"""rigel.junction_fit — the genuine junctions' strand rate κ, fitted over the per-junction strand table.

In a stranded library an annotated junction is genuine RNA, whose reads fall on the minority strand at rate κ; a splice
artifact (gDNA the aligner wrote as spliced), at ½; or reversed, at 1 − κ. The fit maximises that three-class binomial
mixture over κ and the class shares together, orients genuine vs reversed RNA by fitted junction support, compares the
oriented mixture against both the unstranded null (½) and the symmetric (unoriented) mixture, and reads κ as the
``Beta(1, 1)`` posterior mean over the reads the maximum credits to RNA (:func:`fit_junction_strand`,
:func:`genuine_sense_fraction`). How far one place's rate lies from κ is read off the same table
(:func:`_strand_scatter`). Every setting of the search is ``rigel.config.CONSTANTS.junction_fit``.

Read by :attr:`rigel.strand_model.StrandModel.genuine_n_same` and by ``summary.json``'s strand block. Gate:
``tests/test_strand_model.py``'s ``TestGenuineKappa`` and ``tests/test_junction_fit.py``.
"""

from dataclasses import dataclass, replace

import numpy as np

from .config import CONSTANTS


@dataclass(frozen=True, slots=True)
class JunctionStrandFit:
    """The oriented three-class junction fit: the genuine junctions' sense fraction κ, whether the oriented mixture
    identifies a live strand channel over the unstranded null (½) and symmetric mixture, and each class's share —
    genuine RNA, splice artifact, reversed — of the junctions and of their fragments (``None`` where the classes are not
    told apart: no live oriented channel, or one rate for every junction). ``scatter`` is the standard deviation, about
    κ, of one genuine junction's own sense fraction (:func:`_strand_scatter`), or of any junction's where one rate holds
    for all, and ``None`` where the channel is dead or no junction is read twice."""

    kappa: float
    live: bool
    by_junction: tuple[float, float, float] | None = None
    by_fragment: tuple[float, float, float] | None = None
    scatter: float | None = None


def _binom_ll(k: float, n: float, p: float) -> float:
    """Binomial log-likelihood ``k·log(p) + (n − k)·log(1 − p)``, treating ``0·log(0) = 0``."""
    ll = 0.0
    if k > 0.0:
        ll += k * float(np.log(p))
    if n > k:
        ll += (n - k) * float(np.log1p(-p))
    return ll


def fit_junction_strand(n_sense, n_total) -> JunctionStrandFit:
    """Fit and orient the three-class junction mixture over the full per-junction table, and decide whether the
    oriented mixture identifies a live strand channel over both the unstranded null (½) and the unoriented symmetric
    mixture (``w_0 == w_2``).

    When every junction has depth 1, the three-class mixture is unidentifiable (``w_0·κ + w_1·½ + w_2·(1 − κ)`` fixes
    only one scalar rate), so the one-class binomial fit is used directly. Otherwise :func:`genuine_mixture` fits all
    junctions together, classes 0 and 2 are swapped if fitted reversed junction support exceeds genuine support, and
    the channel is live only when the oriented fit beats both ``Binomial(n, ½)`` and the symmetric mixture and clears
    :func:`~rigel.calibration.strand_balance.strand_is_live`.

    Near ½ the classes merge. The scatter of genuine junctions that all lean a little then also fits many artifacts
    beside a few junctions that lean far, and that reading can overstate the lean several times. So where the rate it
    finds is weakly stranded (:func:`~rigel.strand_model.weakly_stranded`), one rate holds for every junction. Artifacts,
    if there are any, make the pooled lean smaller, and the solve then reads too little gDNA. A reversed junction that
    holds a large part of such a library's spliced reads is no longer set aside and can turn the lean over. What takes a
    junction from that rate is not told apart either, so all of it is the scatter: with artifacts in it the strands count
    for less than they are worth, and without it a rate that does scatter would pass for exact."""
    from .calibration.strand_balance import strand_is_live
    from .strand_model import weakly_stranded

    s = np.asarray(n_sense, dtype=np.float64)
    n = np.asarray(n_total, dtype=np.float64)
    keep = n > 0
    s, n = s[keep], n[keep]
    dead = JunctionStrandFit(0.5, False)
    if n.size == 0:
        return dead

    n_reads = float(n.sum())
    s_tot = float(s.sum())
    flip_init = s_tot > 0.5 * n_reads
    k = n - s if flip_init else s
    kn, cnt = np.unique(np.stack([k, n], axis=1), axis=0, return_counts=True)
    k_u, n_u, c_u = kn[:, 0], kn[:, 1], cnt.astype(np.float64)
    m_tot = float(c_u.sum())
    pooled = (s_tot + 1.0) / (n_reads + 2.0)
    at_one_rate = JunctionStrandFit(pooled, True) if strand_is_live(pooled, n_reads) else dead
    if not np.any(n >= 2.0):
        return at_one_rate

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
    if not (
        (fit.loglik - null_loglik) > occam
        or (binom_loglik - null_loglik) > 0.5 * float(np.log(n_reads))
    ):
        return dead

    if m_tot > 1.0:
        sym_loglik = _symmetric_mixture_loglik(k_u, n_u, c_u)
        if not (fit.loglik - sym_loglik) > 0.5 * float(np.log(m_tot)):
            return dead
        if not _log_bf_split(m_gen, m_rev) > 0.0:
            return dead

    kappa = _sense_fraction(fit.minority, fit.reads, flip)
    if not (strand_is_live(kappa, fit.reads) and strand_is_live(kappa, n_reads)):
        return dead
    if weakly_stranded(kappa):
        if at_one_rate.live:
            rate, all_genuine = min(pooled, 1.0 - pooled), np.array([1.0, 0.0, 0.0])
            scatter = _strand_scatter(k_u, n_u, c_u, rate, all_genuine)
            at_one_rate = replace(at_one_rate, scatter=scatter)
        return at_one_rate

    fragments = resp @ (c_u * n_u)
    return JunctionStrandFit(
        kappa=kappa,
        live=True,
        by_junction=tuple(float(x) for x in shares),
        by_fragment=tuple(float(x) for x in fragments / fragments.sum()),
        scatter=_strand_scatter(k_u, n_u, c_u, fit.kappa, fit.shares),
    )


def _strand_scatter(
    k: np.ndarray, n: np.ndarray, c: np.ndarray, kappa: float, shares: np.ndarray
) -> float:
    """How far the minority rate of one genuine junction lies from the library's κ, as a standard deviation.

    The rate is Beta with mean κ and intra-class correlation ρ, so a genuine junction's minority reads are
    beta-binomial, and a reversed one's majority reads are. κ and the class shares are the binomial fit's. ρ is at its
    maximum likelihood, and stands only where it gains more than the Schwarz price of one number over the junctions.
    Otherwise every junction has the library's rate and the scatter is 0. The search is κ's: a scan over log ρ, then
    Brent's method in its best cell. It starts at one part in all the reads, where the scatter would widen no
    junction's count by more than its own counting does."""
    from scipy.optimize import minimize_scalar
    from scipy.special import betaln

    constants = CONSTANTS.junction_fit
    with np.errstate(divide="ignore"):
        log_shares = np.log(shares)[:, None]
    artifact = n * np.log(0.5)

    def loglik(genuine: np.ndarray, reversed_: np.ndarray) -> float:
        rows = log_shares + np.stack([genuine, artifact, reversed_])
        top = rows.max(axis=0)
        return float(c @ (top + np.log(np.exp(rows - top).sum(axis=0))))

    def scattered(log_rho: float) -> float:
        size = np.expm1(-log_rho)
        a, b = kappa * size, (1.0 - kappa) * size
        whole = betaln(a, b)
        return loglik(betaln(k + a, n - k + b) - whole, betaln(n - k + a, k + b) - whole)

    grid = np.linspace(-float(np.log(c @ n)), 0.0, constants.kappa_scan_points)[:-1]
    scanned = [scattered(x) for x in grid]
    i = int(np.argmax(scanned))
    found = minimize_scalar(
        lambda x: -scattered(x),
        bounds=(grid[max(i - 1, 0)], grid[min(i + 1, grid.size - 1)]),
        method="bounded",
        options={"xatol": constants.kappa_tolerance},
    )
    log_rho = float(found.x) if -found.fun >= scanned[i] else float(grid[i])
    genuine, _, reversed_ = _class_log_likelihoods(k, n, kappa)
    if not scattered(log_rho) - loglik(genuine, reversed_) > 0.5 * float(np.log(c.sum())):
        return 0.0
    return float(np.sqrt(kappa * (1.0 - kappa) * np.exp(log_rho)))


def genuine_sense_fraction(n_sense, n_total) -> float:
    """The genuine junctions' sense fraction κ: the ``Beta(1, 1)`` posterior mean ``(minority + 1) / (reads + 2)`` over
    the reads the oriented three-class mixture credits to RNA at its maximum (:func:`fit_junction_strand`), or ½ when
    no live oriented strand channel is identified. Where every junction is genuine and the library is stranded that is
    exactly ``(n_same + 1) / (n_obs + 2)``; it is never 0."""
    return fit_junction_strand(n_sense, n_total).kappa


def _sense_fraction(minority: float, reads: float, flip: bool) -> float:
    """κ from the RNA classes' expected minority reads and reads: their ``Beta(1, 1)`` posterior mean, turned back to
    the sense side when the table was oriented by flipping it."""
    kappa = (minority + 1.0) / (reads + 2.0)
    return 1.0 - kappa if flip else kappa


def _log_bf_split(pos: float, neg: float) -> float:
    """Log Bayes factor of a free Binomial rate under ``Beta(1, 1)`` against ½ on support ``(pos, neg)``."""
    from scipy.special import betaln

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
    are silenced, never acted on."""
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
