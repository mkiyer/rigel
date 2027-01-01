"""Hybrid-capture configuration: ``CaptureConfig`` parameterises the weight model of :mod:`.sampler`."""

from __future__ import annotations

from dataclasses import dataclass


@dataclass
class CaptureConfig:
    """Hybrid-capture simulation configuration.

    Parameters
    ----------
    probes : str or None
        Probe file path, a transcript-coordinate TSV or BED12. Unset disables capture: starts are
        uniform within each template.
    probe_format : {"auto", "transcript", "bed12"}
        ``"auto"`` detects a BED12 row or a transcript-coordinate TSV.
    off_target_weight : float
        Baseline weight of every legal fragment start; positive keeps off-target fragments possible.
    binding_per_base : float
        Scale of probe-mediated binding weight added above ``off_target_weight``. Under the default
        ``pull_mode="max_overlap"``, this multiplies ``max(strength * overlap)`` over contiguous
        probe parts: with ``off_target_weight=1`` and ``binding_per_base=10``, a full 120 bp overlap
        with a strength-1 probe weighs 1201. Under ``pull_mode="linear_thresh"``, it multiplies
        ``mean_strength * clip(u - u0, 0, b - u0)`` over the fragment's probed bases ``u`` (equivalent
        to saturation height ``binding_per_base * (b - u0) * mean_strength`` times the normalized
        threshold response ``clip((u - u0) / (b - u0), 0, 1)``). Under ``pull_mode="mean_probe_bases"``,
        it is the full-capture enrichment factor multiplying the fragment's mean probe strength per
        fragment base ``H(s, w) / w``.
    min_overlap : int
        Minimum overlap, in bases, before probe overlap contributes weight.
    gc_optimum : float
        The GC fraction of the best-binding probe, where its GC strength is 1. 0.55 is the middle of
        the 50-60 % bait GC class that received the highest coverage in solution hybrid selection with
        long RNA baits, against the least at 30-40 % and 70-80 % (Gnirke et al. 2009, Nat Biotechnol
        27:182, Results, "Effects of base composition", which attributes it mostly to hybridisation).
    gc_half_distance : float
        How far a probe's GC fraction lies from ``gc_optimum`` where it binds at half the strength:
        the strength is ``2 ** -((gc - gc_optimum) / gc_half_distance) ** 2``, one at the optimum,
        falling at both GC extremes. 0.21 is measured on the yield per target of a real captured
        library against the target's GC. ``inf`` is the form's own limit, where every probe has GC
        strength 1 regardless of sequence.
    pull_mode : {"max_overlap", "linear_thresh", "mean_probe_bases"}
        How a fragment's overlap with probes translates into capture pull:

        - ``"max_overlap"`` (default): the largest ``strength * overlap`` of one contiguous probe
          part; overlapping probes do not stack and split probes bind only their better part.
        - ``"linear_thresh"``: minimum-overlap threshold and saturation over the fragment's probed
          bases ``u`` (without stacking overlapping probes), giving normalized response
          ``clip((u - overlap_threshold_bp) / (overlap_saturation_bp - overlap_threshold_bp), 0, 1)``
          weighted by mean local probe strength across the covered probe bases. Naturally attenuates
          short fragments and short targets whose overlap cannot reach saturation. All probed bases of
          the fragment count together, whichever probes hold them and wherever they lie. So a fragment
          over the ends of two tiles, or of two probes that meet at a splice junction, is pulled as over
          one probe, and two stubs of 30 bp pass a threshold of 35 that neither passes alone.
        - ``"mean_probe_bases"``: mean local probe strength averaged over every base of the fragment
          (``sum_x h(x) / frag_len`` with ``h(x) = max_p strength_p``), so capture scales with the
          probed share of the fragment and leaves the gDNA fragment-length marginal flat on wide
          templates.
    overlap_threshold_bp : float
        Minimum probed overlap ``u0`` (bp) required before ``pull_mode="linear_thresh"`` produces any
        capture excess above ``off_target_weight``. Must be ``0.0`` unless ``pull_mode="linear_thresh"``.
    overlap_saturation_bp : float or None
        Probed overlap ``b`` (bp) at which ``pull_mode="linear_thresh"`` reaches full saturation.
        Required and strictly greater than ``overlap_threshold_bp`` for ``pull_mode="linear_thresh"``;
        must be ``None`` for other pull modes.
    probe_overhang_bp : int
        Flanking overhang ``delta`` (bp): how far a probe's two outer genomic ends reach on into
        intronic or intergenic sequence. An overhang covers no base that an annotated exon or another
        probe holds. So an end inside an exon or beside another tile stays, and an overhang longer than
        an intron ends where the next exon begins. It pulls gDNA and nascent spans beside the exons and
        changes nothing for an annotated transcript. A probe keeps the strength of its own sequence.
    probe_layout : {"as_is", "central", "partial"}
        Opt-in reshaping of loaded probe intervals against annotated merged exons:

        - ``"as_is"`` (default): loaded probes are used unchanged.
        - ``"central"``: each probed merged exon at least ``partial_min_exon_bp`` long receives one
          centered interior probe of width set by ``central_probe_bp`` and/or
          ``probe_coverage_fraction``, keeping probes away from exon boundaries on long exons.
        - ``"partial"``: each probed merged exon at least ``partial_min_exon_bp`` long keeps only a
          contiguous sub-span of fraction ``probe_coverage_fraction``, leaving the rest unprobed. Where
          it lies is drawn from ``layout_seed``, any place in the exon as likely as another.
    probe_coverage_fraction : float or None
        Fraction in ``(0, 1]`` of exon length covered under ``probe_layout="partial"`` (required) or
        ``"central"`` (optional). Must be ``None`` under ``probe_layout="as_is"``.
    central_probe_bp : int or None
        Fixed probe width (bp) centered inside each probed exon under ``probe_layout="central"``.
        Must be ``None`` under other layouts.
    partial_min_exon_bp : int
        Minimum merged exon length (bp) to reshape under ``probe_layout="central"`` or ``"partial"``;
        shorter exons keep their loaded probes as they are, tile by tile. A probe over a junction of two
        such exons stays whole. Of one that also touches a reshaped exon the part on the shorter exon is
        left. Must be ``0`` under ``probe_layout="as_is"``.
    layout_seed : int
        Seed of the places that ``probe_layout="partial"`` draws (isolated from read simulation draws).
    strength_distribution : {"none", "gamma", "lognormal"}
        Optional stochastic per-probe binding-strength multiplier (mean 1, relative variance
        ``strength_variance``) applied on top of GC strength, drawn once per loaded probe from a
        dedicated RNG seeded by ``strength_seed``:

        - ``"none"`` (default): deterministic GC strength alone; consumes no RNG.
        - ``"gamma"``: ``Gamma(shape=1/V, scale=V)``.
        - ``"lognormal"``: ``LogNormal(mu=-0.5 * sigma^2, sigma=sqrt(log(1 + V)))``.
    strength_variance : float or None
        Relative variance ``V > 0`` of the per-probe strength multiplier when
        ``strength_distribution`` is ``"gamma"`` or ``"lognormal"``; must be ``None`` for ``"none"``. Each
        probe draws its own, so the pull of a whole exon under ``m`` tiles varies by about ``V / m``: a
        panel meant to vary by a given amount from exon to exon needs a larger ``V`` the more tiles lie
        on one.
    strength_seed : int
        Seed for the dedicated per-probe strength RNG (isolated from read simulation draws).
    """

    probes: str | None = None
    probe_format: str = "auto"
    off_target_weight: float = 1.0
    binding_per_base: float = 10.0
    min_overlap: int = 1
    gc_optimum: float = 0.55
    gc_half_distance: float = 0.21
    pull_mode: str = "max_overlap"
    overlap_threshold_bp: float = 0.0
    overlap_saturation_bp: float | None = None
    probe_overhang_bp: int = 0
    probe_layout: str = "as_is"
    probe_coverage_fraction: float | None = None
    central_probe_bp: int | None = None
    partial_min_exon_bp: int = 0
    layout_seed: int = 0
    strength_distribution: str = "none"
    strength_variance: float | None = None
    strength_seed: int = 0
