"""The gDNA and RNA fragment-length laws, and each law's sampling variance.

Builds the library-wide length laws from two of the accumulator's five length pools (the axis ``rigel.scan_payload``
owns), both by one rule, each law from its own pool's counts (:func:`own_count_law`): RNA's from the fragments spliced
across an annotated junction, gDNA's from those that lie wholly between genes, on the strand that holds fewer of them.
Calibration's effective lengths read the laws (gDNA opportunities on the gDNA law, RNA opportunities on the RNA law), and
so does the EM's scorer; this is not a per-fragment length likelihood.

Between genes lies gDNA, and RNA of genes that the annotation lacks. How densely a place is covered does not tell them
apart: it may be such a gene, or gDNA that a probe captured, and a correction that takes the one for the other makes a
law that no fragment has. The strands do. gDNA lies on both alike, captured or not, and the RNA of a gene on one. So a
fragment between genes is read by the chance that its strand is the one that holds fewer, as the region's other fragments
show it (:func:`_read_share`). That says nothing of its own length, so what is read is a fair sample of gDNA's lengths,
and nothing is subtracted.

No region decides by itself. A region is one observation, however many fragments it holds, and gDNA's law leaves the
library's only as far as the others still show it without the one that shows most (:func:`_support`). With one region or
two it is the library's.

RNA stays in it where genes of both strands lie in one region, and in a library without strands, whose RNA lies on both.
It draws gDNA's law towards that RNA's lengths, and the lengths then ask for more gDNA than there is, by up to one over the
part that is gDNA. The introns, and the fragments that cross a boundary, hold more RNA and are not read. Every pool is
reported.

The EM's two length tables are decided later (:mod:`rigel.calibration.shared_length_law`), because that decision needs
calibration's capture efficiencies. Layer 2, opportunity.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from typing import TYPE_CHECKING

import numpy as np
from scipy.special import betainc

from ..config import CONSTANTS
from .shared_length_law import geometric_path
from .sj_opportunity import detilt_pool
from ..scan_payload import N_FRAGMENT_POOLS, POOL_RNA_SPLICED

if TYPE_CHECKING:
    from ..frag_length_model import FragmentLengthModel
    from ..scan_payload import AccumulatorPayload

__all__ = [
    "FLModels",
    "build_fl_models",
    "gdna_fl_mass",
    "rna_fl_mass",
]

#: RNA's: a splice across an annotated sj on the fragment's one surviving path.
_RNA_POOL = POOL_RNA_SPLICED


@dataclass(frozen=True, slots=True)
class FLModels:
    """Library-wide FL distributions (float64[max_size + 1]) and their pool totals.

    * ``*_pmf`` — the laws for scoring and calibration, each from its own pool's counts (:func:`own_count_law`).
    * ``*_counts`` — the histograms they were built from, de-tilted, surfaced as QC through :meth:`rna_model`,
      :meth:`gdna_model` and :meth:`global_model`.

    ``rna_pmf_var`` and ``gdna_pmf_var`` are each law's per-length posterior variance at its fitted smoothing, which
    :mod:`rigel.calibration.shared_length_law` reads to distinguish a difference from noise. Where no fragment measures a
    law (``n_rna`` or ``n_gdna`` 0) it is ``global_pmf`` and the variance zero, which is no precision.
    ``gdna_support`` and ``rna_support``, in ``[0, 1)``, are how well a law of gDNA's own stands without any one region
    (:func:`_support`), and one of RNA's own without any one spliced fragment (:func:`_rna_support`).
    """

    global_pmf: np.ndarray  # unconditional anchor (no prior)
    rna_pmf: np.ndarray  # from the spliced pool's own counts (own_count_law)
    gdna_pmf: (
        np.ndarray
    )  # from those between genes, on the strand that holds fewer, as far as it is supported
    global_counts: np.ndarray  # the accumulator's deposited_lengths — every deposited fragment at L
    rna_counts: np.ndarray  # the spliced pool's histogram, de-tilted
    gdna_counts: np.ndarray  # that of those between genes, de-tilted
    n_rna: float
    n_gdna: float
    max_size: int
    #: float64[N_FRAGMENT_POOLS, max_size + 1] — the five pools unaggregated, straight off the payload, so the report
    #: can show each pool's length law on its own.
    pool_counts: np.ndarray
    rna_pmf_var: np.ndarray
    gdna_pmf_var: np.ndarray
    gdna_support: float
    rna_support: float

    def _empirical(self, counts: np.ndarray) -> "FragmentLengthModel":
        """Wrap a raw count vector as an unfinalized ``FragmentLengthModel``, so its summary statistics read the
        raw histogram with no scoring-side smoothing, like the scanner's QC models."""
        from ..frag_length_model import FragmentLengthModel

        return FragmentLengthModel(max_size=self.max_size, counts=counts.copy())

    def global_model(self) -> "FragmentLengthModel":
        """Empirical global FL distribution as a ``FragmentLengthModel`` (QC)."""
        return self._empirical(self.global_counts)

    def rna_model(self) -> "FragmentLengthModel":
        """Empirical RNA (spliced-annotated) FL distribution (QC)."""
        return self._empirical(self.rna_counts)

    def gdna_model(self) -> "FragmentLengthModel":
        """Empirical gDNA FL distribution (QC): that of the fragments between genes on the strand that holds fewer."""
        return self._empirical(self.gdna_counts)


def _read_share(payload: "AccumulatorPayload") -> np.ndarray:
    """How far each fragment between genes (``payload.intergenic_fragments``) is read as gDNA: the chance that its strand is
    the one that holds fewer, by the ``own`` other fragments of its region on that strand and the ``other`` on the other
    one, whatever split was as likely beforehand, ``I_½(own + 1, other + 1)``.

    A fragment of gDNA is as likely on either strand whatever the others are, so it is read by half on average, in a region
    of one fragment as in one of a million. One of a gene's RNA is read the less the more of it there is. The chance has no
    step: where the strands hold nearly as many, one fragment more or less moves it by next to nothing.
    """
    region, column, _ = payload.intergenic_fragments.T
    held = np.bincount(2 * region + column, minlength=2 * (int(region.max(initial=-1)) + 1))
    held = held.reshape(-1, 2)
    return betainc(np.maximum(held, 1), held[:, ::-1] + 1.0, 0.5)[region, column]


def gdna_fl_mass(payload: "AccumulatorPayload") -> np.ndarray:
    """The gDNA length histogram: the fragments that lie wholly in one intergenic region, each as far as it is read
    (:func:`_read_share`).

    Binned at ``L``, the molecule length, never the covered length, which would collapse gDNA to a spike at twice the
    read length. The accumulator's ``L`` includes the mate gap and excludes spliced-out introns, so it is the molecule
    length for both origins.
    """
    length = payload.intergenic_fragments[:, 2]
    return np.bincount(length, _read_share(payload), minlength=int(payload.max_length) + 1)


def _support(payload: "AccumulatorPayload", laws: FLModels, chance: np.ndarray) -> float:
    """How well a length law of gDNA's own stands without the region between genes that shows most of it.

    ``z`` is what a fragment that is read whole adds to the log likelihood ratio of gDNA's law to RNA's over the pool, at
    the ``chance`` that the pool holds a length, and ``w`` the chance that it is read. Fragments of one region may be alike
    for a reason of its own: a gene that the annotation lacks, or the lengths that fit in it. So a region is one
    observation, ``Σ w z``, however many fragments it holds. Its scatter where there is nothing to show is the mean of its
    square, ``(Σ w z)² + Σ w (1 − w) z²``: that of the fragment, where there is but one. Of the others the ones that show
    most are left out too where the rest shows it more clearly without them, so that one that outweighs the rest does not
    take away what they show."""
    if laws.n_gdna <= 0.0:
        return 0.0
    region, _, length = payload.intergenic_fragments.T
    w, z = _read_share(payload), _shown(laws.gdna_pmf, laws.rna_pmf, chance)[length]
    shown = np.bincount(region, w * z)
    scatter = shown**2 + np.bincount(region, w * (1.0 - w) * z**2)
    others = np.argsort(shown, kind="stable")[:-1]
    return _stands(np.cumsum(shown[others]), np.cumsum(scatter[others]))


def _shown(law: np.ndarray, other: np.ndarray, chance: np.ndarray) -> np.ndarray:
    """What a fragment of each length adds to the log likelihood ratio of ``law`` to ``other`` over a pool that holds a
    length at ``chance``."""
    held, log_ratio = (law > 0.0) & (other > 0.0), np.zeros(law.size)
    log_ratio[held] = np.log(law[held] / other[held])
    chance = _fitted(chance, law.size)
    p_law = float(chance @ law)
    p_other = float(chance @ other)
    if not (p_law > 0.0 and p_other > 0.0):
        return np.zeros(law.size)
    return log_ratio - np.log(p_law / p_other)


def _stands(shown: np.ndarray | float, scatter: np.ndarray | float) -> float:
    """How well a law stands on observations that together show ``shown`` of it with the variance ``scatter``: the part of
    ``shown²`` that the scatter does not make, ``1 − 1/n`` for ``n`` that are all alike, and 0 where they contradict the
    law. Of several sets of them the one that shows it most clearly counts."""
    square = np.maximum(shown, 0.0) ** 2
    valid = (square > 0.0) & np.isfinite(square) & np.isfinite(scatter)
    noise = np.divide(scatter, square, out=np.ones(np.shape(square)), where=valid)
    return float(np.max(1.0 - noise, initial=0.0))


def _rna_support(payload: "AccumulatorPayload", laws: FLModels, chance: np.ndarray) -> float:
    """How well a length law of RNA's own stands against that of all fragments without the spliced fragment that shows
    most of it, as gDNA's does without the region that does (:func:`_support`)."""
    counts = _aligned(rna_fl_mass(payload), laws.max_size)
    at = np.flatnonzero(counts > 0.0)
    if laws.n_rna <= 0.0 or at.size == 0:
        return 0.0
    n, z = counts[at], _shown(laws.rna_pmf, laws.global_pmf, chance)[at]
    n[np.argmax(z)] -= 1.0
    return _stands((n * z).sum(), (n * z * z).sum())


def rna_fl_mass(payload: "AccumulatorPayload") -> np.ndarray:
    """The certified RNA length histogram: fragments that used an annotated sj on their one surviving
    path."""
    return np.asarray(payload.pool_lengths, dtype=np.float64)[_RNA_POOL].copy()


def _aligned(counts: np.ndarray, max_size: int) -> np.ndarray:
    """Align a raw FL count vector to ``max_size + 1`` bins (overflow → last bin)."""
    out = np.zeros(max_size + 1, dtype=np.float64)
    c = np.asarray(counts, dtype=np.float64)
    n = min(out.size, c.size)
    out[:n] = c[:n]
    if c.size > out.size:
        out[max_size] += float(np.sum(c[out.size :], dtype=np.float64))
    return out


def _normalized(v: np.ndarray) -> np.ndarray:
    s = float(v.sum())
    return v / s if s > 0.0 else np.full(v.size, 1.0 / v.size, dtype=np.float64)


def _fitted(raw: np.ndarray, size: int) -> np.ndarray:
    """``raw`` as a float vector of exactly ``size`` entries, zero-padded or cut."""
    out = np.zeros(size, dtype=np.float64)
    v = np.asarray(raw, dtype=np.float64)
    n = min(size, v.size)
    out[:n] = v[:n]
    return out


def _walk_hessian(mu: np.ndarray, step: float) -> np.ndarray:
    """``diag(mu) + K / step`` in upper banded form, ``K`` the first-difference precision of a path over the lengths."""
    n = mu.size
    degree = np.full(n, 2.0)
    degree[0] = degree[-1] = 1.0
    if n == 1:
        degree[0] = 0.0
    ab = np.zeros((2, n), dtype=np.float64)
    ab[1] = mu + degree / step
    ab[0, 1:] = -1.0 / step
    return ab


def _factor_hessian(mu: np.ndarray, step: float) -> np.ndarray:
    """Upper banded Cholesky factor of ``diag(mu) + K / step``, adding the smallest diagonal ridge needed when
    ``mu`` underflows or is negligible relative to ``1 / step``."""
    from scipy.linalg import LinAlgError, cholesky_banded

    ab = _walk_hessian(mu, step)
    try:
        return cholesky_banded(ab)
    except LinAlgError:
        pass
    scale = max(float(ab[1].max()), 1.0)
    if not np.isfinite(scale):
        raise LinAlgError("Hessian contains non-finite entries")
    jitter = float(np.finfo(np.float64).eps) * scale
    while np.isfinite(jitter):
        reg = ab.copy()
        reg[1] += jitter
        try:
            return cholesky_banded(reg)
        except LinAlgError:
            jitter *= 10.0
    raise LinAlgError("Hessian remained non-positive-definite under finite jitter")


def own_count_law(
    raw: np.ndarray, selection: np.ndarray | None, anchor: np.ndarray
) -> tuple[np.ndarray, np.ndarray, float]:
    """An origin's length law from its own counts, read as counts: ``(pmf, per-length variance, step)``.

    The pool's count at length ``l`` is Poisson with mean ``N · s(l) · law(l)``, ``s`` the pool's selection, the divisor
    :func:`~rigel.calibration.sj_opportunity.detilt_pool` de-tilts by (``None`` is no selection): for RNA's spliced pool the
    chance a length-``l`` fragment crosses an annotated junction, for gDNA's the chance it lies wholly between genes. The
    law is the all-fragment law times a smooth deviation, ``law = m · e^d / Z``, ``d`` a first-order random walk over the
    lengths ``m`` holds, its step variance the Laplace-evidence maximum within ``CONSTANTS.fragment_length.law_step_min`` and
    ``law_step_max``. So:

    * a length with counts reads the pool's own law, smoothed at the scale the data support;
    * a length the pool could reach and did not (``s > 0``, no count) is evidence that the law is low there;
    * a length it cannot reach (``s = 0``) carries none, and ``d`` holds its neighbour's value there: ``m``'s shape;
    * an empty pool leaves ``d`` at zero, so the law is ``m`` exactly, with no pseudo-count.

    ``m`` enters only where the pool is uninformative and is never weighed as evidence about the pool's origin, as a
    pseudo-count toward it would be (a minority origin's law would take the majority's shape). The variance is the
    normalised law's posterior variance at the fitted step, by the delta method through ``J = diag(law) − law lawᵀ``:
    ``Var law(l) = law(l)² (e_l − law)ᵀ H⁻¹ (e_l − law)``, ``H`` the posterior Hessian in ``d``. The deviation's level
    cancels in it, so a one-length law carries none, and each term is a squared norm through ``H``'s Cholesky factor,
    so none is negative. An empty pool returns ``m`` with zero variance and step 0: a fallback no count measured, which
    the length decision reads as no measurement, never as a precise law.

    Gate: ``tests/calibration/test_fl.py``.
    """
    m = np.asarray(anchor, dtype=np.float64)
    size = m.size
    counts = _fitted(raw, size)
    if np.any((counts > 0.0) & (m <= 0.0)):
        raise ValueError(
            "a pool count at a length the anchor holds no fragment at: the anchor is every deposited fragment and the "
            "pool is drawn from it, so the two describe different payloads"
        )
    reach = np.ones(size) if selection is None else _fitted(selection, size)
    held = np.flatnonzero(m > 0.0)
    total = float(counts.sum())
    if held.size == 0 or total <= 0.0:
        return m.copy(), np.zeros(size, dtype=np.float64), 0.0
    lo, hi = int(held[0]), int(held[-1]) + 1
    live = (reach[lo:hi] > 0.0) & (m[lo:hi] > 0.0)
    live_total = float(counts[lo:hi][live].sum()) if np.any(live) else 0.0
    if not np.any(live) or live_total <= 0.0:
        return m.copy(), np.zeros(size, dtype=np.float64), 0.0
    log_exposure = np.log(reach[lo:hi][live]) + np.log(m[lo:hi][live])
    log_norm = float(log_exposure.max())
    log_sum = log_norm + float(np.log(np.exp(log_exposure - log_norm).sum()))
    offset = np.zeros(hi - lo)
    offset[live] = np.log(live_total) + log_exposure - log_sum
    step, d, factor = _fit_step(_Deviation(counts[lo:hi], live, offset))
    law = np.zeros(size, dtype=np.float64)
    var = np.zeros(size, dtype=np.float64)
    law[lo:hi], var[lo:hi] = _law_and_variance(m[lo:hi], d, factor)
    return law, var, step


#: The log of the largest double: the clip that keeps a Poisson mean ``e^eta`` finite.
_LOG_MAX = float(np.log(np.finfo(np.float64).max))


@dataclass(frozen=True)
class _Deviation:
    """The deviation ``d`` of a pool's law from the anchor over the anchor's held lengths: the pool's Poisson
    likelihood (``c`` its counts, ``offset`` the log mean at ``d = 0``, ``live`` where the pool can reach a length)
    under a first-order random walk over the lengths, of step variance ``step``."""

    c: np.ndarray
    live: np.ndarray
    offset: np.ndarray

    def objective(self, d: np.ndarray, step: float) -> tuple[float, np.ndarray]:
        """The negative log posterior at ``d``, up to a constant, and the Poisson means."""
        eta = np.clip(self.offset + d, -_LOG_MAX, _LOG_MAX)
        mu = np.where(self.live, np.exp(eta), 0.0)
        penalty = float(np.sum(np.diff(d) ** 2)) / (2.0 * step)
        return float(np.sum(mu - np.where(self.live, self.c * eta, 0.0))) + penalty, mu

    def mode(self, step: float, d: np.ndarray):
        """The deviation's mode at one step variance: Newton with step halving on a convex objective."""
        from scipy.linalg import cho_solve_banded

        k = CONSTANTS.fragment_length
        f, mu = self.objective(d, step)
        for _ in range(k.law_newton_steps):
            walk = np.zeros_like(d)
            diff = np.diff(d)
            walk[:-1] -= diff
            walk[1:] += diff
            grad = (mu - np.where(self.live, self.c, 0.0)) + walk / step
            direction = cho_solve_banded((_factor_hessian(mu, step), False), -grad)
            if not np.all(np.isfinite(direction)):
                break
            scale = 1.0
            while True:
                trial = d + scale * direction
                f_trial, mu_trial = self.objective(trial, step)
                # halve until the objective falls, or until the step no longer moves the iterate at all
                if (
                    f_trial <= f
                    or scale <= 0.0
                    or scale * np.abs(direction).max()
                    <= np.finfo(np.float64).eps * (1.0 + np.abs(d).max())
                ):
                    break
                scale *= 0.5
            if f_trial > f:
                break  # no step lowers the objective: the mode, to rounding
            change = f - f_trial
            d, f, mu = trial, f_trial, mu_trial
            if change <= k.law_newton_tolerance * max(1.0, abs(f)):
                break
        return d, f, mu

    def evidence(self, log_step: float, d0: np.ndarray):
        """``(log evidence, mode, Hessian factor)`` at step variance ``exp(log_step)``, Newton started from ``d0``."""
        step = float(np.exp(log_step))
        d, f, mu = self.mode(step, d0)
        factor = _factor_hessian(mu, step)
        width = d.size
        log_det = 2.0 * float(np.log(factor[1]).sum())
        # the path's first-difference precision has pseudo-determinant `width`; its constant mode is the likelihood's
        log_prior = 0.5 * (np.log(width) - (width - 1) * np.log(step))
        return -f + log_prior - 0.5 * log_det, d, factor


def _fit_step(walk: _Deviation) -> tuple[float, np.ndarray, np.ndarray]:
    """``(step, mode, Hessian factor)`` at the step variance of maximal Laplace evidence, searched between
    ``CONSTANTS.fragment_length.law_step_min`` and ``law_step_max``. Each evaluation starts Newton from the last one's
    mode."""
    from scipy.optimize import minimize_scalar

    k = CONSTANTS.fragment_length
    state = {"d": np.zeros(walk.c.size)}

    def evidence(log_step: float):
        value, d, factor = walk.evidence(log_step, state["d"])
        state["d"] = d
        return value, d, factor

    search = minimize_scalar(
        lambda x: -evidence(x)[0],
        bounds=(np.log(k.law_step_min), np.log(k.law_step_max)),
        method="bounded",
        options={"xatol": k.law_step_tolerance},
    )
    step = float(np.exp(search.x))
    _, d, factor = evidence(float(search.x))
    return step, d, factor


def _law_and_variance(m: np.ndarray, d: np.ndarray, factor: np.ndarray):
    """The normalised law ``m · e^d / Z`` and its per-length delta-method variance through the Hessian's factor."""
    from scipy.linalg import solve_banded

    held_max = float(d[m > 0.0].max())
    w = m * np.exp(np.clip(d - held_max, -_LOG_MAX, 0.0))
    f = w / w.sum()
    width = f.size
    if width == 1:
        # one length holds probability one, whatever the factor: no variance (the solve below can read it as 0/0)
        return f, np.zeros(1)
    # H = UᵀU with U the upper banded factor, so (e_l − f)ᵀ H⁻¹ (e_l − f) = |U⁻ᵀ (e_l − f)|², a block of lengths per
    # solve: the right-hand side is dense, and the whole support at once would hold width² doubles. The expansion
    # diag(H⁻¹) − 2 H⁻¹f + fᵀH⁻¹f is linear in the width but cancels where the law is near a point mass; the squared
    # norm never goes negative.
    lower = np.zeros((2, width), dtype=np.float64)
    lower[0] = factor[1]
    lower[1, :-1] = factor[0, 1:]
    quadratic = np.empty(width, dtype=np.float64)
    block = CONSTANTS.fragment_length.law_variance_block
    for first in range(0, width, block):
        last = min(width, first + block)
        rhs = np.repeat(-f[:, None], last - first, axis=1)
        rhs[np.arange(first, last), np.arange(last - first)] += 1.0
        whitened = solve_banded((1, 0), lower, rhs)
        quadratic[first:last] = np.einsum("ij,ij->j", whitened, whitened)
    return f, f * f * quadratic


def build_fl_models(
    payload: "AccumulatorPayload",
    *,
    sj_opportunity: np.ndarray,
    gdna_opportunity: np.ndarray,
) -> FLModels:
    """Build the global, RNA and gDNA FL pmfs from one payload, in one frame.

    All three histograms come off the same payload, so they agree on what a fragment length is. The anchor is
    ``payload.deposited_lengths``, every deposited fragment at its own ``L``, and the component pools
    (:func:`rna_fl_mass`, :func:`gdna_fl_mass`) are drawn from exactly that population. It is unconditional given
    deposit: it excludes what the accumulator rejects (too long, ambiguous path, strand-undefined, empty), each counted
    in ``payload.qc``. No outside anchor can be passed: a scanner-frame anchor measures length by other rules, and
    shrinking toward it would read a ruler mismatch as composition.

    Each pool is read at its own selection, because the two differ:

    * ``sj_opportunity`` — the chance a uniformly placed length-``w`` fragment crosses an annotated sj
      (:mod:`rigel.calibration.sj_opportunity`); longer fragments do so more often.
    * ``gdna_opportunity`` — the chance it lies wholly between genes (:mod:`rigel.calibration.gdna_opportunity`); longer
      ones do so less often.

    :func:`fl_models_from_histograms` is the kernel over three free histograms, for tests. A histogram does not tell one
    region from another, so the support of either law is read here. A law lies on the geometric path from the all-fragment
    law to the one that its pool shows, RNA's at :func:`_rna_support` and gDNA's at :func:`_support`.
    """
    laws = fl_models_from_histograms(
        global_counts=payload.deposited_lengths,
        rna_counts=rna_fl_mass(payload),
        rna_selection=sj_opportunity,
        gdna_counts=gdna_fl_mass(payload),
        gdna_selection=gdna_opportunity,
        max_size=int(payload.max_length),
        pool_counts=payload.pool_lengths,
    )
    support = _rna_support(payload, laws, sj_opportunity)
    rna = geometric_path(laws.global_pmf, laws.rna_pmf, support)
    laws = replace(laws, rna_pmf=rna, rna_support=support)
    support = _support(payload, laws, gdna_opportunity)
    gdna = geometric_path(laws.global_pmf, laws.gdna_pmf, support)
    return replace(laws, gdna_pmf=gdna, gdna_support=support)


def fl_models_from_histograms(
    *,
    global_counts: np.ndarray,
    rna_counts: np.ndarray,
    gdna_counts: np.ndarray,
    max_size: int,
    pool_counts: np.ndarray | None = None,
    rna_selection: np.ndarray | None = None,
    gdna_selection: np.ndarray | None = None,
) -> FLModels:
    """The kernel: three histograms in, three pmfs out, with each component pmf's sampling variance.

    Production reaches it only through :func:`build_fl_models`; it exists so tests can exercise the laws over anchors
    and pools no real payload produces. ``rna_counts`` and ``gdna_counts`` are raw counts at their selections (``None``: no
    selection), read by :func:`own_count_law`; :class:`FLModels` keeps them de-tilted for the report.
    """
    global_pmf = _normalized(_aligned(global_counts, max_size))

    def read(raw, selection):
        raw = _aligned(raw, max_size)
        pmf, var, step = own_count_law(raw, selection, global_pmf)
        # the report's histogram, de-tilted with its pool total preserved; a pool whose fragments all lie at lengths that
        # it cannot reach has measured nothing
        seen = raw if selection is None else detilt_pool(raw, selection)
        return pmf, var, seen, float(raw.sum()) if step > 0.0 else 0.0

    rna_pmf, rna_var, rna_seen, n_rna = read(rna_counts, rna_selection)
    gdna_pmf, gdna_var, gdna_seen, n_gdna = read(gdna_counts, gdna_selection)
    return FLModels(
        global_pmf=global_pmf,
        rna_pmf=rna_pmf,
        gdna_pmf=gdna_pmf,
        global_counts=_aligned(global_counts, max_size),
        rna_counts=rna_seen,
        gdna_counts=gdna_seen,
        pool_counts=(
            np.zeros((N_FRAGMENT_POOLS, max_size + 1), dtype=np.float64)
            if pool_counts is None
            else np.asarray(pool_counts, dtype=np.float64)
        ),
        n_rna=n_rna,
        n_gdna=n_gdna,
        max_size=int(max_size),
        rna_pmf_var=rna_var,
        gdna_pmf_var=gdna_var,
        gdna_support=float(n_gdna > 0.0),
        rna_support=float(n_rna > 0.0),
    )
