"""Design capture panels that do not tile whole genes, to judge a capture reader on.

`design_suite_probes.py` tiles every exon of a captured gene, so any rule that takes one exon as evidence for another
looks right on it. Real probe sets are not held to that. Three designs, each drawn from its own fixed seed:

  whole-exons   every merged exonic block is targeted with probability 1/2, independently of its gene, and tiled
  one-per-gene  half the genes get exactly one probe, centred on a random exonic base
  anywhere      seven genes in ten get between one probe and as many as would tile them (log-uniform), centred on
                random exonic bases; one probe in ten falls on a random base of the gene's span instead

Every probe is a single genomic block. One that lies wholly on unknown bases (N) is dropped, since no fragment can be drawn
there and the simulator refuses it. The output is a BED12, which a panel config names under `capture.configs`.

    python scripts/sim/design_scattered_probes.py --gtf genes.gtf --fasta genome.fa --refs chr21 chr22 \\
        --design anywhere -o anywhere.bed
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pysam
from design_suite_probes import PROBE_LENGTH_BP

from rigel.sim.intervals import merge_intervals
from rigel.transcript import Transcript

#: Each design's seed, fixed so a panel is reproducible from its name.
SEEDS = {"whole-exons": 7, "one-per-gene": 8, "anywhere": 9}

Probe = tuple[str, int]


def _exons(transcripts: list[Transcript]) -> tuple[dict[str, tuple[str, list]], dict[str, list]]:
    """The exon intervals of each gene, with its reference, and of each reference, in first-seen order."""
    by_gene: dict[str, tuple[str, list]] = {}
    by_ref: dict[str, list] = {}
    for transcript in transcripts:
        exons = [(exon.start, exon.end) for exon in transcript.exons]
        by_gene.setdefault(str(transcript.g_id), (str(transcript.ref), []))[1].extend(exons)
        by_ref.setdefault(str(transcript.ref), []).extend(exons)
    return by_gene, by_ref


def _whole_exons(by_ref: dict[str, list], rng: np.random.Generator, length: int) -> list[Probe]:
    probes = []
    for ref, exons in by_ref.items():
        for start, end in merge_intervals(exons):
            if rng.random() < 0.5:
                n_probes = max(1, (end - start) // length)  # a block shorter than a probe still takes one, centred on it
                gap = (end - start - n_probes * length) / (n_probes + 1)
                probes += [(ref, round(start + gap * (i + 1) + length * i)) for i in range(n_probes)]
    return probes


def _on_exonic_bases(exons: list, n_probes: int, rng: np.random.Generator, length: int) -> list[int]:
    """The starts of ``n_probes`` probes, each centred on an exonic base drawn uniformly."""
    blocks = merge_intervals(exons)
    widths = np.array([end - start for start, end in blocks])
    drawn = rng.choice(len(blocks), size=n_probes, p=widths / widths.sum())
    return [int(blocks[i][0] + rng.integers(0, widths[i]) - length // 2) for i in drawn]


def _one_per_gene(by_gene: dict, rng: np.random.Generator, length: int) -> list[Probe]:
    return [
        (ref, _on_exonic_bases(exons, 1, rng, length)[0])
        for ref, exons in by_gene.values()
        if rng.random() < 0.5
    ]


def _anywhere(by_gene: dict, rng: np.random.Generator, length: int) -> list[Probe]:
    probes = []
    for ref, exons in by_gene.values():
        if rng.random() >= 0.7:
            continue
        blocks = merge_intervals(exons)
        tiled = max(1, sum(end - start for start, end in blocks) // length)
        n_probes = max(1, int(np.exp(rng.uniform(0, np.log(tiled + 1)))))
        off_exon = rng.random(n_probes) < 0.1
        for start, off in zip(_on_exonic_bases(exons, n_probes, rng, length), off_exon):
            if off:
                start = int(rng.integers(blocks[0][0], blocks[-1][1])) - length // 2
            probes.append((ref, start))
    return probes


def design(transcripts: list[Transcript], name: str, probe_length: int = PROBE_LENGTH_BP) -> list[Probe]:
    """The ``(reference, start)`` of every probe of the design ``name``, sorted and without duplicates."""
    by_gene, by_ref = _exons(transcripts)
    rng = np.random.default_rng(SEEDS[name])
    if name == "whole-exons":
        probes = _whole_exons(by_ref, rng, probe_length)
    else:
        probes = {"one-per-gene": _one_per_gene, "anywhere": _anywhere}[name](by_gene, rng, probe_length)
    return sorted({(ref, max(0, start)) for ref, start in probes})


def on_known_bases(probes: list[Probe], fasta: Path, probe_length: int = PROBE_LENGTH_BP) -> list[Probe]:
    """The probes that hold at least one base the genome states."""
    with pysam.FastaFile(str(fasta)) as genome:
        return [
            (ref, start)
            for ref, start in probes
            if genome.fetch(ref, start, start + probe_length).upper().strip("N")
        ]


def write_bed12(probes: list[Probe], path: Path, probe_length: int = PROBE_LENGTH_BP) -> None:
    with open(path, "w") as handle:
        for i, (ref, start) in enumerate(probes):
            end = start + probe_length
            row = (ref, start, end, f"p{i}", 0, "+", start, end, 0, 1, probe_length, 0)
            handle.write("\t".join(map(str, row)) + "\n")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gtf", type=Path, required=True)
    ap.add_argument("--fasta", type=Path, required=True)
    ap.add_argument("--refs", nargs="+", help="keep only these references (default: all)")
    ap.add_argument("--design", choices=sorted(SEEDS), required=True)
    ap.add_argument("-o", "--out", type=Path, required=True)
    args = ap.parse_args()
    transcripts = Transcript.read_gtf(str(args.gtf), parse_mode="warn-skip")
    if args.refs:
        transcripts = [transcript for transcript in transcripts if str(transcript.ref) in args.refs]
    probes = on_known_bases(design(transcripts, args.design), args.fasta)
    write_bed12(probes, args.out)
    print(f"{args.design}: {len(probes):,} probes -> {args.out}")


if __name__ == "__main__":
    main()
