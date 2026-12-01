"""rigel.junction_fit — the genuine junctions' strand rate κ, fitted over the per-junction strand table.

In a stranded library an annotated junction is genuine RNA, whose reads fall on the minority strand at rate κ; a splice
artifact (gDNA the aligner wrote as spliced), at ½; or reversed, at 1 − κ. The fit orients genuine vs reversed RNA
from independent junction support, maximises that three-class binomial mixture over κ and the class shares together,
compares the oriented mixture against the unstranded null (½), and reads κ as the ``Beta(1, 1)`` posterior mean over
the reads the maximum credits to RNA (:func:`fit_junction_strand`, :func:`genuine_sense_fraction`). Every setting of
the search is ``rigel.config.CONSTANTS.junction_fit``.

Read by :attr:`rigel.strand_model.StrandModel.genuine_n_same` and by ``summary.json``'s strand block
(:func:`junction_classes`). Gate: ``tests/test_strand_model.py``'s ``TestGenuineKappa`` and ``tests/test_junction_fit.py``.
"""

from dataclasses import dataclass

import numpy as np

from .config import CONSTANTS


@dataclass(frozen=True, slots=True)
class JunctionStrandFit:
    """The oriented three-class junction fit: the genuine junctions' sense fraction κ, whether the oriented mixture
    identifies a live strand channel over the unstranded null (½), each class's share — genuine RNA, splice artifact,
    reversed — of the junctions and of their fragments (``None`` when no live oriented channel is found), and the
    effective RNA sense/total read counts ``(n_sense, n_total)`` backing κ and its posterior uncertainty."""

    kappa: float
    live: bool
    by_junction: tuple[float, float, float] | None
    by_fragment: tuple[float, float, float] | None
    n_sense: float = 0.0
    n_total: float = 0.0


def _binom_ll(k: float, n: float, p: float) -> float:
    """Binomial log-likelihood ``k·log(p) + (n − k)·log(1 − p)``, treating ``0·log(0) = 0``."""
    ll = 0.0
    if k > 0.0:
        ll += k * float(np.log(p))
    if n > k:
        ll += (n - k) * float(np.log1p(-p))
    return ll


def _fit_binomial(s: np.ndarray, n: np.ndarray, c: np.ndarray) -> JunctionStrandFit:
    """One-class binomial fit over the supplied junctions."""
    from .calibration.strand_balance import strand_discriminability

    n_tot = float(c @ n)
    if not n_tot > 0.0:
        return JunctionStrandFit(0.5, False, None, None, 0.0, 0.0)
    s_tot = float(c @ s)
    kappa = (s_tot + 1.0) / (n_tot + 2.0)
    if strand_discriminability(kappa, n_tot) <= 0.0:
        return JunctionStrandFit(0.5, False, None, None, 0.0, 0.0)
    return JunctionStrandFit(
        kappa=kappa,
        live=True,
        by_junction=(1.0, 0.0, 0.0),
        by_fragment=(1.0, 0.0, 0.0),
        n_sense=s_tot,
        n_total=n_tot,
    )


def _fit_unstranded_deep(
    s: np.ndarray, n: np.ndarray, c: np.ndarray, deep: np.ndarray
) -> JunctionStrandFit:
    """Compare a shared sense rate with singleton RNA and unstranded deeper junctions."""
    pooled = _fit_binomial(s, n, c)
    shallow = ~deep
    if not np.any(shallow):
        return pooled
    singletons = _fit_binomial(s[shallow], n[shallow], c[shallow])
    if not singletons.live:
        return pooled

    s1, n1 = singletons.n_sense, singletons.n_total
    s2, n2 = float(c[deep] @ s[deep]), float(c[deep] @ n[deep])
    total = n1 + n2
    ll_pool = _binom_ll(s1 + s2, total, (s1 + s2) / total)
    ll1 = _binom_ll(s1, n1, s1 / n1)
    ll2 = _binom_ll(s2, n2, s2 / n2)
    # Separate fitted rates add one parameter. Then check that fixing the deeper rate
    # at 1/2 also explains the counts better than the shared rate.
    if ll1 + ll2 - ll_pool <= 0.5 * float(np.log(total)) or ll1 + n2 * np.log(0.5) <= ll_pool:
        return pooled

    sites = float(c.sum())
    return JunctionStrandFit(
        kappa=singletons.kappa,
        live=True,
        by_junction=(float(c[shallow].sum()) / sites, float(c[deep].sum()) / sites, 0.0),
        by_fragment=(n1 / total, n2 / total, 0.0),
        n_sense=s1,
        n_total=n1,
    )


def fit_junction_strand(n_sense, n_total) -> JunctionStrandFit:
    """Fit and orient the three-class junction mixture, and decide whether it beats the unstranded null (½).

    Only junctions with depth ``n >= 2`` can identify the three-class mixture ``(κ, w_0, w_1, w_2)`` without the
    depth-1 degeneracy ``½·Bern(κ) + ½·Bern(1 − κ) ≡ Bern(½)``. When ``n >= 2`` junctions exist, the symmetric
    three-class mixture (:func:`genuine_mixture`) is fitted on ``n >= 2`` and oriented by fitted junction count
    ``M_0 = Σ c·r_0`` vs ``M_2 = Σ c·r_2`` so ``shares[0] >= shares[2]`` always holds. Singletons alone use a
    one-class binomial fit. When deeper junctions are consistent with an unstranded rate, a two-rate likelihood
    comparison determines whether they share the singleton rate (:func:`_fit_unstranded_deep`).

    When ``n >= 2`` departs from ``Binomial(n, ½)``, orientation and liveness are decided jointly across both strata
    (``n >= 2`` and ``n == 1``) using each stratum's oriented log-likelihood gain over the symmetric/unstranded null
    (``Δ_{n≥2}`` vs ``Δ_{d1,agree}`` and ``Δ_{d1,oppose}``). Once ``n >= 2``'s orientation is confirmed, a single
    nested model comparison (shared rate ``H_pool`` vs artifact ``H_art`` and two-rate ``H_het``, guarded by
    ``strand_discriminability``) decides uniformly for all ``M_{n≥2} >= 1`` whether agreeing depth-1 singletons are
    homogeneous enough to enter the effective RNA counts ``(n_sense, n_total)`` backing κ and its uncertainty.
    """
    from .calibration.strand_balance import strand_discriminability

    s, n, c = _junction_groups(n_sense, n_total)
    if n.size == 0:
        return JunctionStrandFit(0.5, False, None, None, 0.0, 0.0)

    deep = n >= 2.0
    if not np.any(deep):
        return _fit_binomial(s, n, c)

    m_tot = float(c.sum())
    s2, n2, c2 = s[deep], n[deep], c[deep]
    m_n2 = float(c2.sum())
    constants = CONSTANTS.junction_fit
    fit = genuine_mixture(s2, n2, c2)
    shallow = ~deep
    n1_tot = 0.0
    d1_sense = 0.0
    if np.any(shallow):
        s1, n1, c1 = s[shallow], n[shallow], c[shallow]
        n1_tot = float(c1 @ n1)
        d1_sense = float(c1 @ s1)

    m0 = float(c2 @ fit.responsibilities[0])
    m2 = float(c2 @ fit.responsibilities[2])

    if abs(m2 - m0) <= constants.kkt_slack and n1_tot > 0.0:
        flip = d1_sense > (n1_tot - d1_sense)
    else:
        flip = m2 > m0
    if flip:
        k_oriented = n2 - s2
        order = np.lexsort((n2, k_oriented))
        k_oriented, n2, c2 = k_oriented[order], n2[order], c2[order]
        fit = genuine_mixture(k_oriented, n2, c2)
        m_gen = float(c2 @ fit.responsibilities[0])
        m_rev = float(c2 @ fit.responsibilities[2])
    else:
        k_oriented = s2
        m_gen, m_rev = m0, m2

    shares = fit.shares
    resp = fit.responsibilities
    null_loglik = float(c2 @ (n2 * np.log(0.5)))
    n_reads_n2 = float(c2 @ n2)
    n_share_params = max(int(np.count_nonzero(shares > constants.kkt_slack)) - 1, 0)
    occam = 0.5 * float(np.log(n_reads_n2)) + 0.5 * n_share_params * float(np.log(max(m_n2, 1.0)))
    if not (fit.loglik - null_loglik) > occam:
        return _fit_unstranded_deep(s, n, c, deep)

    gen_reads = float(c2 @ (resp[0] * n2))
    gen_minor = float(c2 @ (resp[0] * k_oriented))
    gen_kappa = (gen_minor + 1.0) / (gen_reads + 2.0)
    p_maj = max(gen_kappa, 1.0 - gen_kappa)

    # Compute exact oriented gains of both strata relative to ``flip``.
    s1_agree = 0.0
    s1_oppose = 0.0
    delta_d1_agree = 0.0
    delta_d1_oppose = 0.0
    delta_d1_agree_cap = 0.0
    delta_d1_oppose_cap = 0.0
    if n1_tot > 0.0:
        # Class 0's majority side is sense when flip is True, antisense when flip is False.
        s1_agree = d1_sense if flip else (n1_tot - d1_sense)
        s1_oppose = n1_tot - s1_agree
        null_d1 = n1_tot * float(np.log(0.5))
        if s1_agree > s1_oppose:
            p_emp = s1_agree / n1_tot
            delta_d1_agree = _binom_ll(s1_agree, n1_tot, p_emp) - null_d1
            delta_d1_agree_cap = _binom_ll(s1_agree, n1_tot, min(p_emp, p_maj)) - null_d1
        elif s1_oppose > s1_agree:
            p_emp = s1_oppose / n1_tot
            delta_d1_oppose = _binom_ll(s1_oppose, n1_tot, p_emp) - null_d1
            delta_d1_oppose_cap = _binom_ll(s1_oppose, n1_tot, min(p_emp, p_maj)) - null_d1

    delta_n2 = 0.0
    sym_gain = 0.0
    if m_tot > 1.0:
        sym_loglik = _symmetric_mixture_loglik(k_oriented, n2, c2)
        delta_n2 = max(fit.loglik - sym_loglik, 0.0)
        sym_gain = max(sym_loglik - null_loglik, 0.0)

    # Decision 1a: depth-1 strictly outweighs n >= 2 in the opposite direction.
    if m_tot > 1.0 and delta_d1_oppose > delta_n2:
        if not (
            (shares[2] <= constants.kkt_slack or (delta_d1_oppose_cap - delta_n2) > sym_gain)
            and (delta_d1_oppose - delta_n2) > 0.5 * float(np.log(m_tot))
            and s1_oppose + m_rev > s1_agree + m_gen
            and _log_bf_split(s1_oppose + m_rev, s1_agree + m_gen) > 0.0
        ):
            return JunctionStrandFit(0.5, False, None, None, 0.0, 0.0)
        d1_kappa = (d1_sense + 1.0) / (n1_tot + 2.0)
        if strand_discriminability(d1_kappa, n1_tot) <= 0.0:
            return JunctionStrandFit(0.5, False, None, None, 0.0, 0.0)
        f0, f1, f2 = (float(x) for x in (resp @ (c2 * n2)))
        total_f = n1_tot + f0 + f1 + f2
        m_art = max(m_n2 - m_gen - m_rev, 0.0)
        return JunctionStrandFit(
            kappa=d1_kappa,
            live=True,
            by_junction=((n1_tot + m_rev) / m_tot, m_art / m_tot, m_gen / m_tot),
            by_fragment=((n1_tot + f2) / total_f, f1 / total_f, f0 / total_f),
            n_sense=d1_sense,
            n_total=n1_tot,
        )

    # Decision 1b: n >= 2's orientation is not outweighed.
    if not (m_gen > 0.0 and shares[0] > constants.kkt_slack):
        return JunctionStrandFit(0.5, False, None, None, 0.0, 0.0)

    if strand_discriminability(gen_kappa, gen_reads) <= 0.0:
        return JunctionStrandFit(0.5, False, None, None, 0.0, 0.0)

    if m_tot > 1.0:
        n2_confirmed = (
            m_n2 >= 2.0
            and _log_bf_split(m_gen, m_rev) > 0.0
            and (delta_n2 - delta_d1_oppose) > 0.5 * float(np.log(m_n2))
        )
        if not n2_confirmed:
            if not (
                (shares[2] <= constants.kkt_slack or delta_d1_agree_cap > sym_gain)
                and n1_tot > 0.0
                and s1_agree > s1_oppose
                and _log_bf_split(m_gen + s1_agree, m_rev + s1_oppose) > 0.0
                and (delta_n2 + delta_d1_agree) > 0.5 * float(np.log(m_tot))
            ):
                return JunctionStrandFit(0.5, False, None, None, 0.0, 0.0)

    # Decision 2: uniform nested homogeneity check for crediting agreeing depth-1 singletons.
    include_d1 = False
    if n1_tot > 0.0 and s1_agree > s1_oppose:
        gen_maj = gen_reads - gen_minor
        p_n2 = gen_maj / gen_reads
        p_d1 = s1_agree / n1_tot
        p_pool = (gen_maj + s1_agree) / (gen_reads + n1_tot)
        ll_n2 = _binom_ll(gen_maj, gen_reads, p_n2)
        ll_pool = _binom_ll(gen_maj + s1_agree, gen_reads + n1_tot, p_pool)
        ll_art = ll_n2 + n1_tot * float(np.log(0.5))
        if ll_pool > ll_art:
            if p_d1 >= p_n2:
                homog = True
            else:
                delta_het = ll_n2 + _binom_ll(s1_agree, n1_tot, p_d1) - ll_pool
                homog = delta_het <= 0.5 * float(np.log(gen_reads + n1_tot))
            if homog:
                pool_kappa = (gen_minor + s1_oppose + 1.0) / (gen_reads + n1_tot + 2.0)
                include_d1 = strand_discriminability(pool_kappa, gen_reads + n1_tot) > 0.0

    fragments = resp @ (c2 * n2)
    if include_d1:
        n_total_eff = fit.reads + n1_tot
        n_minor_eff = fit.minority + s1_oppose
        m_art = max(m_n2 - m_gen - m_rev, 0.0)
        by_junction = ((n1_tot + m_gen) / m_tot, m_art / m_tot, m_rev / m_tot)
        f0, f1, f2 = (float(x) for x in fragments)
        total_f = n1_tot + f0 + f1 + f2
        by_fragment = ((n1_tot + f0) / total_f, f1 / total_f, f2 / total_f)
    elif m_gen <= m_rev + constants.kkt_slack and n1_tot > 0.0:
        # Depth >= 2 is tied and depth-1 is heterogeneous: depth-1 carries the only orientation.
        d1_kappa = (d1_sense + 1.0) / (n1_tot + 2.0)
        if strand_discriminability(d1_kappa, n1_tot) <= 0.0:
            return JunctionStrandFit(0.5, False, None, None, 0.0, 0.0)
        f0, f1, f2 = (float(x) for x in fragments)
        total_f = n1_tot + f0 + f1 + f2
        m_art = max(m_n2 - m_gen - m_rev, 0.0)
        return JunctionStrandFit(
            kappa=d1_kappa,
            live=True,
            by_junction=((n1_tot + m_gen) / m_tot, m_art / m_tot, m_rev / m_tot),
            by_fragment=((n1_tot + f0) / total_f, f1 / total_f, f2 / total_f),
            n_sense=d1_sense,
            n_total=n1_tot,
        )
    else:
        n_total_eff = fit.reads
        n_minor_eff = fit.minority
        by_junction = tuple(float(x) for x in shares)
        by_fragment = tuple(float(x) for x in fragments / fragments.sum())
    n_sense_eff = n_total_eff - n_minor_eff if flip else n_minor_eff
    kappa = _sense_fraction(n_minor_eff, n_total_eff, flip)
    return JunctionStrandFit(
        kappa=kappa,
        live=True,
        by_junction=by_junction,
        by_fragment=by_fragment,
        n_sense=n_sense_eff,
        n_total=n_total_eff,
    )


def genuine_sense_fraction(n_sense, n_total) -> float:
    """The genuine junctions' sense fraction κ: the ``Beta(1, 1)`` posterior mean ``(minority + 1) / (reads + 2)`` over
    the reads the oriented three-class mixture credits to RNA at its maximum (:func:`fit_junction_strand`), or ½ when
    no live oriented strand channel is identified. Where every junction is genuine and the library is stranded that is
    exactly ``(n_same + 1) / (n_obs + 2)``; it is never 0."""
    return fit_junction_strand(n_sense, n_total).kappa


@dataclass(frozen=True, slots=True)
class JunctionClasses:
    """The three-class fit at its maximum, read as a library diagnostic: the genuine junctions' sense fraction
    (:func:`genuine_sense_fraction`), and each class's share — genuine RNA, splice artifact, reversed — of the
    junctions and of their fragments. An unstranded, tied, or empty table has no shares."""

    kappa: float
    by_junction: tuple[float, float, float] | None
    by_fragment: tuple[float, float, float] | None


def junction_classes(n_sense, n_total) -> JunctionClasses:
    """:func:`genuine_sense_fraction`'s fit, with the class shares it maximises over: by junction, the shares
    themselves; by fragment, each class's expected reads at the maximum over all the junctions' reads."""
    fit = fit_junction_strand(n_sense, n_total)
    return JunctionClasses(fit.kappa, fit.by_junction, fit.by_fragment)


def _sense_fraction(minority: float, reads: float, flip: bool) -> float:
    """κ from the RNA classes' expected minority reads and reads: their ``Beta(1, 1)`` posterior mean, turned back to
    the sense side when the table was oriented by flipping it."""
    kappa = (minority + 1.0) / (reads + 2.0)
    return 1.0 - kappa if flip else kappa


def _junction_groups(n_sense, n_total) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """The table as the fit reads it: junctions with no read dropped, and identical ``(sense, total)`` rows collapsed
    with their multiplicity. Returns ``(s, n, c)``."""
    s = np.asarray(n_sense, dtype=np.float64)
    n = np.asarray(n_total, dtype=np.float64)
    keep = n > 0
    s, n = s[keep], n[keep]
    if n.size == 0:
        empty = np.empty(0, dtype=np.float64)
        return empty, empty, empty
    sn, cnt = np.unique(np.stack([s, n], axis=1), axis=0, return_counts=True)
    return sn[:, 0], sn[:, 1], cnt.astype(np.float64)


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
