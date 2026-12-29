"""Small libraries whose capture probes are known: the reader's test bench.

Every fragment is laid on one reference, base by base, and a probe acts on fragments: a fragment's yield rises with the
bases of its best probe it holds. So every object's true capture efficiency is a count, not a model's."""

from __future__ import annotations

import dataclasses

import numpy as np

from rigel.calibration import capture_efficiency as CE
from rigel.calibration.effective_length import (
    UNBOUNDED_REACH,
    conserved_cut_shares,
    contained_eff_length,
    crossing_eff_length,
)
from rigel.calibration.gdna_density import BackgroundLaw, background_law
from rigel.calibration.signature import BIT_EXON_POS, BIT_INTRON_POS
from rigel.config import CalibrationConfig

LENGTHS = np.array([120, 180, 240, 320])
FL = np.zeros(LENGTHS.max() + 1)
FL[LENGTHS] = [0.2, 0.3, 0.3, 0.2]
PROBE = 120
#: What each base of its best probe adds to a fragment's yield.
GAIN = 5.0


@dataclasses.dataclass
class Library:
    """Genes of exons and introns between intergenic gaps, on one reference, with probes at known places."""

    signature: np.ndarray
    start: np.ndarray
    end: np.ndarray
    gene: np.ndarray
    #: Each probe's first base, in order, and what a base of it adds.
    probes: np.ndarray
    gain: np.ndarray

    @property
    def exon(self) -> np.ndarray:
        return self.signature == BIT_EXON_POS

    @property
    def intron(self) -> np.ndarray:
        return self.signature == BIT_INTRON_POS

    @property
    def length(self) -> np.ndarray:
        return self.end - self.start

    @property
    def n_regions(self) -> int:
        return self.start.size

    def yields(self) -> list[np.ndarray]:
        """The yield of a fragment of each length at every base it may start, 1 where it holds no probe."""
        x = np.arange(self.end[-1])
        out = []
        for w in LENGTHS:
            added = np.zeros(x.size)
            for p, gain in zip(self.probes, self.gain):
                first = max(p - w + 1, 0)
                at = x[first : p + PROBE]
                held = np.minimum(at + w, p + PROBE) - np.maximum(at, p)
                added[first : p + PROBE] = np.maximum(added[first : p + PROBE], gain * held)
            out.append((1.0 + added) * (x + w <= self.end[-1]))
        return out

    def truth(self) -> np.ndarray:
        """Every object's efficiency, regions then boundaries: its fragments' mean yield; 1 where it can hold none."""
        size = 2 * self.n_regions - 1
        num, den = np.zeros(size), np.zeros(size)
        cut = self.end[:-1]
        for w, each in zip(LENGTHS, self.yields()):
            total = np.concatenate([[0.0], np.cumsum(each)])
            lo = np.concatenate([self.start, np.maximum(cut - w + 1, 0)])
            # a fragment that crosses the last cut has the last region's bases to end in
            fits = np.clip(self.end[-1] - w + 1, lo[self.n_regions :], cut)
            hi = np.concatenate([np.maximum(self.end - w + 1, self.start), fits])
            num += FL[w] * (total[hi] - total[lo])
            den += FL[w] * (hi - lo)
        return np.where(den > 0.0, num / np.maximum(den, 1e-300), 1.0)

    def draw(self, rate: float, seed: int, copies: np.ndarray | None = None) -> np.ndarray:
        """gDNA counts of every object at ``rate`` fragments a base where nothing is captured; ``copies``: each region's
        own multiple of it."""
        rng = np.random.default_rng(seed)
        n = self.n_regions
        count = np.zeros(2 * n - 1)
        each_base = np.repeat(np.ones(n) if copies is None else copies, self.length)
        for w, each in zip(LENGTHS, self.yields()):
            x = np.repeat(np.arange(self.end[-1]), rng.poisson(rate * FL[w] * each * each_base))
            i, j = (np.searchsorted(self.end, y, side="right") for y in (x, x + w - 1))
            np.add.at(count, i[i == j], 1.0)
            for a, b in zip(i[i < j], j[i < j]):
                count[n + a : n + b] += 1.0
        return count

    def opportunity(self) -> tuple[np.ndarray, np.ndarray]:
        """Every object's opportunity, and the part of it that counts each fragment once."""
        length = self.length.astype(np.float64)
        crossing = float(crossing_eff_length(FL, UNBOUNDED_REACH, UNBOUNDED_REACH))
        a, b = conserved_cut_shares(FL, length[:-1], length[1:], UNBOUNDED_REACH, UNBOUNDED_REACH)
        S = np.concatenate(
            [contained_eff_length(length, FL), np.full(self.n_regions - 1, crossing)]
        )
        return S, np.concatenate([np.ones(self.n_regions), (a + b) / crossing])

    def background(self, count: np.ndarray) -> BackgroundLaw:
        """The gDNA law of the intergenic regions, as the solve fits it."""
        S, _ = self.opportunity()
        at = np.flatnonzero(self.signature == 0)
        return background_law(count[at], S[at], CalibrationConfig().intron_departure_prior)

    def rna(self, density: float | np.ndarray = 0.05) -> np.ndarray:
        """Each region's RNA: ``density`` fragments an exon base before capture, captured as its gDNA is."""
        S, _ = self.opportunity()
        n = self.n_regions
        return self.exon * density * np.maximum(S[:n], 1.0) * self.truth()[:n]

    def junctions(self) -> tuple[np.ndarray, np.ndarray]:
        """The regions each junction joins: a gene's exons on either side of each of its introns."""
        source = np.flatnonzero(self.exon[:-2] & self.intron[1:-1] & self.exon[2:])
        return source, source + 2

    def spliced(self, rna: np.ndarray) -> np.ndarray:
        """The RNA spliced at each junction where the regions hold ``rna`` whole: of what its two exons hold a base, a
        mean fragment's worth."""
        S, _ = self.opportunity()
        each = rna / np.maximum(S[: self.n_regions], 1.0)
        a, b = self.junctions()
        return LENGTHS @ FL[LENGTHS] * 0.5 * (each[a] + each[b])

    def read(
        self,
        count: np.ndarray,
        *,
        rna: np.ndarray | None = None,
        error: np.ndarray | float = 0.0,
        strands: tuple | None = None,
        n_threads: int = 1,
        second: int | None = None,
        **changes,
    ) -> CE.CaptureReading:
        """The reading of these counts, each known to a log ``error``, with ``rna`` whole on the regions and spliced
        between them alike. ``strands`` is the reader's own argument and by default that of a library that keeps none, so
        that a strand keeps no information. ``changes`` replace the reader's arguments. From region ``second`` on the
        library lies on a second reference, and no fragment crosses onto it."""
        S, weight = self.opportunity()
        n = self.n_regions
        rna = self.rna() if rna is None else rna
        error = np.broadcast_to(error, count.shape).astype(np.float64)
        obs_region = changes.get("obs_region", count[:n] + rna)
        held = np.rint(np.concatenate([obs_region, changes.get("obs_boundary", count[n:])]))
        up = np.ceil(0.5 * held)
        inside = self.signature != 0
        free = np.concatenate([inside, inside[1:] & inside[:-1]])
        args = dict(
            signature=self.signature,
            count_region=count[:n],
            eff_region=S[:n],
            obs_region=obs_region,
            error_region=error[:n],
            count_boundary=count[n:],
            eff_boundary=S[n:],
            obs_boundary=count[n:],
            error_boundary=error[n:],
            strands=(up, held - up, free, np.zeros(free.size, bool), 0.5, 0.0)
            if strands is None
            else strands,
            ref_id=np.zeros(n, np.int32),
            start=self.start,
            end=self.end,
            gdna_fl_pmf=FL,
            boundary_conserved_share=weight[n:] * S[n:],
            rna_region=rna,
            rna_boundary=np.zeros(n - 1),
            rna_junction=self.spliced(rna),
            junctions=self.junctions(),
            background=self.background(count),
            n_threads=n_threads,
        )
        if strands is None:
            args["strands_kept"] = 0.0
        if second is not None:
            args["ref_id"] = (np.arange(n) >= second).astype(np.int32)
            first = np.where(args["ref_id"], self.start[second], 0)
            args["start"], args["end"] = self.start - first, self.end - first
            for name in args:
                if "boundary" in name:
                    args[name] = np.delete(args[name], second - 1)
            *each, kappa, scatter = args["strands"]
            args["strands"] = *(np.delete(x, n + second - 1) for x in each), kappa, scatter
        return CE.fit_capture_reading(**(args | changes))


def assigned(total, against, kappa: float, uncaptured) -> tuple[np.ndarray, np.ndarray]:
    """The gDNA that the solve assigns to objects with RNA of one strand, and its log error. Of their ``total``
    fragments ``against`` lie on the column which that RNA reaches only by the share ``1 - kappa``. Where the columns
    show gDNA by three standard errors it is what they show. Elsewhere the solve presumes an object to be
    ``uncaptured``, and assigns that many to a log error of 0.8."""
    shown = (against - (1.0 - kappa) * total) / (kappa - 0.5)
    blur = np.sqrt(np.maximum(against, 1.0)) / (kappa - 0.5)
    seen = shown >= 3.0 * blur
    count = np.where(seen, np.clip(shown, 0.0, total), np.minimum(uncaptured, total))
    return count, np.where(seen, blur / np.maximum(shown, blur), 0.8)


def efficiency(reading: CE.CaptureReading) -> np.ndarray:
    """Every object's published efficiency, regions then boundaries."""
    return np.concatenate([reading.efficiency_region, reading.efficiency_boundary])


def library(genes, gap: int = 6000) -> Library:
    """``genes``: for each, its pieces as (is exon, bases) and its probes as (start from the gene's own, gain a base) or
    the start alone."""
    signature, length, gene, probes, at = [0], [gap], [-1], [], gap
    for g, (pieces, starts) in enumerate(genes):
        for s in starts:
            first, gain = s if isinstance(s, tuple) else (s, GAIN)
            probes.append((at + first, gain))
        for exon, bases in pieces:
            signature.append(BIT_EXON_POS if exon else BIT_INTRON_POS)
            length.append(bases)
            gene.append(g)
            at += bases
        signature.append(0), length.append(gap), gene.append(-1)
        at += gap
    end = np.cumsum(length)
    probes = np.array(sorted(probes), dtype=np.float64).reshape(-1, 2)
    return Library(
        np.array(signature, np.uint8),
        end - np.array(length),
        end,
        np.array(gene),
        probes[:, 0].astype(np.int64),
        probes[:, 1],
    )


def tile(start: int, bases: int) -> list[int]:
    """Probes end to end over an exon, centred on it; one probe where the exon is shorter."""
    n = max(1, bases // PROBE)
    first = start + (bases - n * PROBE) // 2
    return [first + PROBE * i for i in range(n)]


def partly_probed(seed: int, n_genes: int = 120, probed: float = 0.4) -> Library:
    """Genes of six exons, each exon probed or not on its own: a design that captures parts of genes."""
    rng = np.random.default_rng(seed)
    genes = []
    for _ in range(n_genes):
        pieces, starts, at = [], [], 0
        for i in range(6):
            bases = int(rng.choice([40, 90, 150, 300, 900]))
            if rng.random() < probed:
                starts += tile(at, bases)
            pieces.append((True, bases))
            at += bases
            if i < 5:
                bases = int(rng.choice([80, 150, 700, 2000]))
                pieces.append((False, bases))
                at += bases
        genes.append((pieces, starts))
    return library(genes)
