"""rigel.rrna — the ribosomal RNA genes a reference must hold.

Ribosomal RNA is most of the RNA in a cell. Its genes lie in the genome in copies of one repeat (the 45S precursor, from
which 18S, 5.8S and 28S are cut), and most gene annotations leave them out. A fragment of it then has no transcript to
belong to, and Rigel counts it as gDNA, or as the nascent RNA of a gene that spans the repeat. One function finds what
an annotation lacks (:func:`missing_genes`): `rigel rrna` adds these genes, and `rigel index` refuses an annotation that
lacks one for an RNA. So the index accepts what the command has written. It lines the copies up with the package's units
alone, so after a run with ``--units`` the two can differ, but only over a gene that holds a part of an RNA.

A copy is found by four stretches of the unit, two of 18S and two of 28S, that are the same base for base in species as
far apart as human, fly, yeast and Arabidopsis (:data:`CONSERVED`), so no species has to be named. They lie in every
copy in one order, which distinguishes it from the copies beside it (:func:`find_copies`). How far it reaches, and where
each RNA begins and ends, is then read by lining it up with a whole unit: the best of those the package carries and any
the user gives.

Ribosomal RNA is transcribed from one strand. The opposite strand of a copy gets a gene for another reason: kits that
deplete ribosomal RNA use probes antisense to it, and what is left of them is sequenced with the library. A library that
was not depleted with such probes has no fragments there.

Gate: ``tests/test_rrna.py``.
"""

from __future__ import annotations

import gzip
import logging
import os
import re
import tempfile
from collections.abc import Iterable, Iterator
from dataclasses import dataclass, replace
from difflib import SequenceMatcher
from importlib import resources
from itertools import groupby, pairwise
from pathlib import Path

import numpy as np

from .config import CONSTANTS
from .types import Strand

__all__ = [
    "CONSERVED",
    "OPPOSITE",
    "Copy",
    "Exons",
    "Gene",
    "Site",
    "Unit",
    "annotate",
    "check_annotation",
    "counted",
    "find_copies",
    "find_sites",
    "lacking_rnas",
    "load_units",
    "missing_genes",
    "open_genome",
    "read_annotation",
    "scan_genome",
    "shortfall",
]

logger = logging.getLogger(__name__)

#: Stretches of the ribosomal unit, in its order, by the RNA they lie in. They are the same base for base in human, mouse,
#: chicken, frog, fly, worm, yeast and Arabidopsis. Each of 46 other animals, plants and fungi looked up in GenBank holds
#: one of them so at the least, which is enough to find a copy, and 33 of the 41 with both RNAs on record hold all four.
#: Each is long enough that chance puts none in a genome: GRCh38 holds them at its eight copies and nowhere else.
CONSERVED: dict[str, tuple[str, bytes]] = {
    "18S.1": ("18S", b"GAGGGCAAGTCTGGTGCCAGCAGCCGCGGTAATTCCAGCTC"),
    "18S.2": ("18S", b"GTCCCTGCCCTTTGTACACACCGCCCGTCGCT"),
    "28S.1": ("28S", b"AACGGCGGGAGTAACTATGACTCTCTTAAGGTAGCCAAATGCCTCGTCAT"),
    "28S.2": ("28S", b"AGGGAACGTGAGCTGGGTTTAGACCGTCGTGAGACAGGTTAGTTTTACCCTACT"),
}

_COMPLEMENT = bytes.maketrans(b"ACGTUNacgtun", b"TGCAANtgcaan")

#: The strand opposite each.
OPPOSITE = {Strand.POS: Strand.NEG, Strand.NEG: Strand.POS}


def reverse_complement(sequence: bytes) -> bytes:
    return sequence.translate(_COMPLEMENT)[::-1]


def counted(n: int, one: str, many: str) -> str:
    """A number and what it counts: ``1 copy``, ``1,109 genes``."""
    return f"{n:,} {one if n == 1 else many}"


# ---- the genome, and the copies it holds ----


@dataclass(frozen=True, slots=True, order=True)
class Site:
    """One conserved stretch in a genome, half-open on the reference's plus strand."""

    ref: str
    start: int
    end: int
    strand: Strand
    name: str

    @property
    def rna(self) -> str:
        return CONSERVED[self.name][0]


@dataclass(frozen=True, slots=True, order=True)
class Copy:
    """One copy of the repeat: the conserved stretches it holds, in the reference's order."""

    sites: tuple[Site, ...]

    @property
    def ref(self) -> str:
        return self.sites[0].ref

    @property
    def strand(self) -> Strand:
        return self.sites[0].strand

    @property
    def start(self) -> int:
        return self.sites[0].start

    @property
    def end(self) -> int:
        return self.sites[-1].end

    def turned(self, exons: Exons) -> bool:
        """Whether its stretches lie in exons of the opposite strand alone, as where the gene's strand is annotated wrong."""

        def held(strand: Strand) -> list[bool]:
            return [exons.hold(s.ref, strand, s.start, s.end) for s in self.sites]

        return all(held(OPPOSITE[self.strand])) and not any(held(self.strand))

    def spanned(self, exons: Exons, strand: Strand) -> bool:
        """Whether one exon of ``strand`` runs from the copy's first stretch to its last."""
        return exons.hold(self.ref, strand, self.start, self.end, one=True)

    def __str__(self) -> str:
        return f"{self.ref}:{self.start + 1:,}-{self.end:,} ({self.strand.to_str()})"


def find_sites(ref: str, sequence: bytes) -> list[Site]:
    """Every conserved stretch in one upper-case reference sequence, on either strand, in the reference's order."""
    sites = []
    for name, (_, stretch) in CONSERVED.items():
        for strand, pattern in ((Strand.POS, stretch), (Strand.NEG, reverse_complement(stretch))):
            at = sequence.find(pattern)
            while at >= 0:
                sites.append(Site(ref, at, at + len(pattern), strand, name))
                at = sequence.find(pattern, at + 1)
    return sorted(sites)


def find_copies(ref: str, sequence: bytes, longest: Unit) -> list[Copy]:
    """The copies in one upper-case reference sequence, in its order. Along a strand, the next copy begins at the stretch
    that comes out of its turn in the unit, at one beyond a gap in the assembly, and at one farther off than a copy of
    the ``longest`` unit reaches."""
    sites = find_sites(ref, sequence)
    copies: list[list[Site]] = []
    for strand, order in ((Strand.POS, list(CONSERVED)), (Strand.NEG, list(CONSERVED)[::-1])):
        held: list[Site] = []
        for site in (s for s in sites if s.strand == strand):
            if not held or (
                order.index(site.name) <= order.index(held[-1].name)
                or site.end - held[0].start > longest.reach
                or longest.gap in sequence[held[-1].end : site.start]
            ):
                held = []
                copies.append(held)
            held.append(site)
    return sorted(Copy(tuple(held)) for held in copies)


def _check_index(fasta_file: str | Path, indexes: list[Path]) -> None:
    """Refuse a genome's index that is not the one samtools makes of the file now. By one made before the file was changed,
    a place is looked up where another lies, though every name and length may be right."""
    import pysam

    with tempfile.TemporaryDirectory() as folder:
        fresh = [Path(folder, name) for name in ("fai", "gzi")]
        pysam.faidx(str(fasta_file), "--fai-idx", str(fresh[0]), "--gzi-idx", str(fresh[1]))
        for index, now in zip(indexes, fresh):
            if index.read_bytes() != now.read_bytes():
                raise ValueError(
                    f"The index {index} is not the one that samtools makes of this genome: it was made before the genome "
                    "was changed, or by another program. What is looked up by it may lie elsewhere. Make it anew with "
                    f"'samtools faidx {fasta_file}'."
                )


def open_genome(fasta_file: str | Path):
    """The genome, open for looking up its sequences, or a refusal that states why it cannot be."""
    import pysam

    with open(fasta_file, "rb") as probe:
        head = probe.read(14)
    packed = head[:2] == b"\x1f\x8b"
    # bgzip marks its header, plain gzip does not
    if packed and head[12:] != b"BC":
        raise ValueError(
            f"{fasta_file} is packed with plain gzip, in which no sequence can be looked up. Unpack it, or pack it with "
            f"bgzip instead: gunzip -c {fasta_file} | bgzip > genome_bgzip.fa.gz"
        )
    # asked before it is opened: htslib may end the program where it cannot write one of them
    indexes = [Path(f"{fasta_file}{suffix}") for suffix in (".fai", ".gzi")[: 1 + packed]]
    lost = [index.name for index in indexes if not index.exists()]
    if lost and not os.access(indexes[0].parent, os.W_OK):
        raise ValueError(
            f"{fasta_file} has no index, {' and '.join(lost)}, and none can be written beside it. Run 'samtools faidx' on "
            "a copy of the genome in a folder you can write to."
        )
    try:
        if not lost:
            logger.info("[START] Checking the index of %s", fasta_file)
            _check_index(fasta_file, indexes)
        return pysam.FastaFile(str(fasta_file))
    except (OSError, pysam.SamtoolsError) as exc:
        raise ValueError(f"{fasta_file} cannot be read as a FASTA file: {exc}") from exc


def scan_genome(genome, units: list[Unit]) -> dict[Copy, list[_Piece]]:
    """Every copy in a genome (:func:`open_genome`), in its order, with the pieces of it that line up with a unit."""
    longest = max(units, key=lambda unit: len(unit.sequence))
    found = {}
    for ref in genome.references:
        sequence = genome.fetch(ref).upper().encode()
        copies = find_copies(ref, sequence, longest)
        lined = dict(_lined_up(sequence, copies, units))
        found.update((copy, lined[copy]) for copy in copies)
    return found


# ---- the annotation ----


class Exons:
    """Exons ``(ref, strand, start, end)``, to look up on each reference and strand what lies in them."""

    def __init__(self, exons: Iterable[tuple[str, Strand, int, int]]) -> None:
        by_place: dict[tuple[str, Strand], list[tuple[int, int]]] = {}
        for ref, strand, start, end in exons:
            by_place.setdefault((ref, strand), []).append((start, end))
        self.refs = {ref for ref, _ in by_place}
        self._merged, self._single, self._spans = {}, {}, {}
        for place, spans in by_place.items():
            spans.sort()
            starts, ends = [], []
            for start, end in spans:
                if ends and start <= ends[-1]:
                    ends[-1] = max(ends[-1], end)
                else:
                    starts.append(start)
                    ends.append(end)
            self._merged[place] = np.array(starts), np.array(ends)
            # how far the exons reach that start at or before each
            self._spans[place] = starts, ends = np.array(spans).T
            self._single[place] = starts, np.maximum.accumulate(ends)

    def hold(self, ref: str, strand: Strand, start: int, end: int, *, one: bool = False) -> bool:
        """Whether every base of an interval lies in an exon, and with ``one`` all in the same exon."""
        place = (self._single if one else self._merged).get((ref, strand))
        if place is None:
            return False
        starts, ends = place
        i = int(np.searchsorted(starts, start, side="right")) - 1
        return i >= 0 and end <= int(ends[i])

    def share(self, copy: Copy) -> bool:
        """Whether 18S or 28S of a copy that holds both lies only in exons that hold a stretch of the other too, as the
        precursor's does, so that it has no gene of its own."""
        between = [pair for pair in pairwise(copy.sites) if pair[0].rna != pair[1].rna]
        if not between or (copy.ref, copy.strand) not in self._spans:
            return False
        ((left, right),) = between
        starts, ends = self._spans[copy.ref, copy.strand]
        own = (left.start < starts) | (ends < right.end)
        over = [(starts <= site.start) & (site.end <= ends) for site in copy.sites]
        return any(there.any() and not (there & own).any() for there in over)


#: The names this module gives its genes, whatever an annotation writes around them, and the number of the copy in them.
_NAME = re.compile(rb"((?:(?:45S|18S|5\.8S|28S)-)?rRNA-(\d+)(?:-antisense)?)")


def _opened(path):
    """A file's bytes, unpacked if it is gzipped."""
    with open(path, "rb") as probe:
        packed = probe.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rb") if packed else open(path, "rb")


def _lines(path) -> Iterator[bytes]:
    """A file's lines, unpacked if it is gzipped."""
    with _opened(path) as handle:
        try:
            yield from handle
        except EOFError as exc:
            raise ValueError(
                f"{path} is cut short, as by a broken download. Get it again."
            ) from exc


def check_annotation(gtf_file: str | Path, genome: list[str]) -> None:
    """Refuse a file without one exon on the genome's sequences: it cannot be their annotation. One that is shows within
    a few lines."""
    on_genome = {ref.encode() for ref in genome}
    seen, unnamed = {}, False
    for line in _lines(gtf_file):
        ref, tab, rest = line.partition(b"\t")
        if not tab or ref.startswith(b"#"):
            continue
        seen[ref.decode(errors="replace")] = None
        fields = rest.split(b"\t", 7)
        if ref in on_genome and len(fields) == 8 and fields[1] == b"exon":
            if b"transcript_id " in fields[7]:
                return
            unnamed = True
    if unnamed:
        raise ValueError(
            f"{gtf_file} is not a GTF file: its exons have no transcript_id. If it is GFF3, turn it into GTF first, for "
            "instance with 'gffread -T'."
        )
    raise ValueError(
        f"{gtf_file} has no exon on any sequence of the genome. "
        + (
            f"It names its sequences {CONSTANTS.qc.examples(seen)}, the genome {CONSTANTS.qc.examples(genome)}: use an "
            "annotation of this genome that gives them the same names."
            if seen
            else "It is empty, or not a GTF file."
        )
    )


def read_annotation(gtf_file: str | Path, refs: Iterable[str]) -> tuple[Exons, dict[str, int]]:
    """The exons a GTF puts on ``refs``, and the names in it that are like those this module gives, each with its copy's
    number. Nothing else of it is read or judged: a record that is no exon, or is malformed, is left for ``rigel index``
    to name."""
    wanted = {ref.encode(): ref for ref in refs}
    strands = {b"+": Strand.POS, b"-": Strand.NEG}
    exons, names = [], {}
    for line in _lines(gtf_file):
        if b"rRNA-" in line:
            names.update((name.decode(), int(n)) for name, n in _NAME.findall(line))
        ref, _, rest = line.partition(b"\t")
        if ref not in wanted:
            continue
        fields = rest.split(b"\t", 6)
        if len(fields) == 7 and fields[1] == b"exon" and fields[5] in strands:
            if fields[2].isdigit() and fields[3].isdigit():
                start, end = int(fields[2]) - 1, int(fields[3])
                exons.append((wanted[ref], strands[fields[5]], start, end))
    return Exons(exons), names


# ---- the unit, and lining a copy up with it ----

#: The RNAs cut from a unit, in its order, ...
RNAS = ("18S", "5.8S", "28S")
#: ... and the other names the large one goes by, in yeast and plants and in worms.
_LARGE = {"25S": "28S", "26S": "28S"}


@dataclass(frozen=True, slots=True)
class Unit:
    """One species' ribosomal unit: its sequence, sense, and where each RNA lies in it."""

    name: str
    sequence: bytes
    parts: dict[str, tuple[int, int]]

    @property
    def seed(self) -> int:
        """How long a stretch is that two unrelated sequences of the unit's size are not expected to share: there are
        more words ``k`` bases long than pairs of places to find one at, ``4**k > n**2``. A copy is lined up by the
        stretches of this length it shares with the unit."""
        return len(self.sequence).bit_length()

    @property
    def gap(self) -> bytes:
        """As many unknown bases as a seed is long. Nothing lines up across them, so a copy ends there."""
        return b"N" * self.seed

    @property
    def reach(self) -> int:
        """How far a copy may stretch: insertions lengthen some, by as much again."""
        return 2 * len(self.sequence)


def _records(path) -> Iterator[tuple[str, bytes]]:
    """``(header, sequence)`` of each FASTA record, plain or gzipped."""
    header, lines = None, []
    for line in _lines(path):
        if line.startswith(b">"):
            if header is not None:
                yield header, b"".join(lines).upper().replace(b"U", b"T")
            header, lines = line[1:].decode().strip(), []
        else:
            lines.append(line.strip())
    if header is not None:
        yield header, b"".join(lines).upper().replace(b"U", b"T")


_PLACED = re.compile(r"([\d.]+S)[=:](.*)", re.IGNORECASE)
_SPAN = re.compile(r"<?(\d+)(?:-|\.\.)>?(\d+)[,;]?")


def _unit(path, header: str, sequence: bytes) -> Unit:
    """One record of a unit file. A place in its header that cannot be read is refused, and one it does not give is told
    of: that RNA would silently get no gene."""
    name, *fields = header.split() or ["without a name"]
    record = f"{path}, record {name}:"
    sites = [s for s in find_sites(name, sequence) if s.strand == Strand.POS]
    if not sites:
        raise ValueError(
            f"{record} it holds none of the four sequences that Rigel finds a copy by. Give a whole unit, or its 18S or "
            "28S alone, and the sense strand."
        )
    if len({s.name for s in sites}) < len(sites):
        raise ValueError(
            f"{record} it holds more than one unit. Give one, from the start of the precursor to its end."
        )
    parts = {}
    for field in fields:
        placed = _PLACED.fullmatch(field)
        if placed is None:
            continue
        rna, span = placed[1].upper(), _SPAN.fullmatch(placed[2])
        rna = _LARGE.get(rna, rna)
        if rna not in RNAS or span is None:
            raise ValueError(
                f"{record} cannot read {field!r}. Give the position of an RNA as 18S=3658-5526, and use the names 18S, 5.8S and "
                "28S (or 25S, 26S)."
            )
        first, last = int(span[1]), int(span[2])
        if not 1 <= first <= last <= len(sequence):
            raise ValueError(f"{record} {field!r} is no stretch of its {len(sequence):,} bases")
        parts[rna] = (first - 1, last)
        for site in sites:
            if site.rna == rna and not (first <= site.start + 1 and site.end <= last):
                raise ValueError(
                    f"{record} {field!r} cannot be right: bases {site.start + 1}-{site.end} are {rna} too"
                )
    held = {s.rna for s in sites}
    if not parts and len(held) == 1:
        parts = {sites[0].rna: (0, len(sequence))}
    # a unit with 18S and 28S has the 5.8S between them
    unplaced = [rna for rna in (RNAS if len(held) > 1 else held) if rna not in parts]
    if unplaced:
        logger.warning(
            "The header of %s in %s does not give the position of its %s, so its copies get no gene for that beside the one of "
            "the whole unit. Write the header as '>%s 18S=3658-5526 5.8S=6597-6753 28S=7921-12971', with its own numbers.",
            name,
            path,
            " or its ".join(unplaced),
            name,
        )
    return Unit(name, sequence, parts)


def load_units(extra: str | Path | None = None) -> list[Unit]:
    """The units the package carries and, first, those of the user's FASTA ``extra``.

    A record is one unit, sense, from the start of the precursor to its end. Its header may give the positions of the RNAs,
    1-based as GenBank does (``18S=3658-5526 5.8S=6597-6753 28S=7921-12971``, or ``18S=3658..5526``). A record that does
    not is read as one RNA if it holds the stretches of one, and else gives its copies the whole unit's gene alone."""
    given = []
    if extra is not None:
        given = [_unit(extra, *record) for record in _records(extra)]
        if not given:
            raise ValueError(f"{extra} holds no FASTA record")
    with resources.as_file(resources.files(__package__) / "data" / "ribosomal_units.fa") as own:
        return given + [_unit(own, *record) for record in _records(own)]


_Runs = tuple[tuple[int, int, int], ...]


@dataclass(frozen=True, slots=True)
class _Piece:
    """What of a copy lines up with ``unit``: matched runs ``(unit, sense, length)`` in order, where ``sense`` counts
    along the copy's own strand of a reference of ``length`` bases."""

    length: int
    strand: Strand
    unit: Unit
    runs: _Runs

    @property
    def last(self) -> int:
        """Where the piece ends along the copy's strand."""
        return self.runs[-1][1] + self.runs[-1][2]

    @property
    def extent(self) -> tuple[int, int]:
        """Where the piece lies on the reference's plus strand."""
        return self.span(0, len(self.unit.sequence))

    @property
    def whole(self) -> bool:
        """Whether it reaches from one end of the unit to the other, as far as a seed shows."""
        first, last = self.runs[0][0], self.runs[-1][0] + self.runs[-1][2]
        return max(first, len(self.unit.sequence) - last) < self.unit.seed

    def span(self, first: int, last: int) -> tuple[int, int] | None:
        """The unit's bases ``[first, last)`` on the reference's plus strand, as far as the piece holds them. An end that
        lies between two matched runs is read off the run inside the span, and never past the one outside it: what lies
        between may be longer or shorter here than in the unit."""
        inside = [i for i, (at, _, n) in enumerate(self.runs) if at < last and at + n > first]
        if not inside:
            return None
        i, j = inside[0], inside[-1]
        at, start, _ = self.runs[i]
        start -= at - first if i or at < first else 0
        if i:
            start = max(start, self.runs[i - 1][1] + self.runs[i - 1][2])
        at, end, n = self.runs[j]
        more = j + 1 < len(self.runs)
        end += last - at if more or at + n > last else n
        if more:
            end = min(end, self.runs[j + 1][1])
        if end - start < self.unit.seed:
            return None
        return (
            (start, end) if self.strand == Strand.POS else (self.length - end, self.length - start)
        )

    def matched(self, first: int, last: int) -> np.ndarray:
        """The bases of the reference's plus strand that line up with the unit's ``[first, last)``."""
        sense = np.concatenate(
            [
                np.arange(max(at, first), min(at + n, last)) + start - at
                for at, start, n in self.runs
            ]
        )
        return sense if self.strand == Strand.POS else self.length - 1 - sense


def _agreement(a: bytes, b: bytes) -> int:
    """The bases two stretches between common neighbours agree in less those they differ in. Where one is the longer, the
    bases it has over the other count as different, and lie where the rest then agrees best."""
    n = min(len(a), len(b))
    if n == 0:
        return -max(len(a), len(b))
    x, y = np.frombuffer(a, np.uint8), np.frombuffer(b, np.uint8)
    before = np.concatenate([[0], np.cumsum(x[:n] == y[:n])])
    after = np.concatenate([[0], np.cumsum(x[::-1][:n] == y[::-1][:n])])
    return 2 * int((before + after[::-1]).max()) - max(len(a), len(b))


def _grow(unit: bytes, sense: bytes, seed: int) -> tuple[list[tuple[int, int, int]], int]:
    """From a common start, the runs ``(unit, sense, length)`` in which two sequences go on matching and their score: the
    shared stretches of ``seed`` bases in order, longest first, kept up to where the bases that agree outnumber those that
    differ by most."""
    seeds = [[s[i : i + seed] for i in range(len(s) - seed + 1)] for s in (unit, sense)]
    runs: list[tuple[int, int, int]] = []
    score = best = kept = 0
    at = (0, 0)
    for a, b, n in SequenceMatcher(None, *seeds, autojunk=False).get_matching_blocks()[:-1]:
        n += seed - 1
        # the seeds of two runs a base or two apart overlap
        over = max(at[0] - a, at[1] - b, 0)
        a, b, n = a + over, b + over, n - over
        if n <= 0:
            continue
        score += _agreement(unit[at[0] : a], sense[at[1] : b]) + n
        runs.append((a, b, n))
        at = (a + n, b + n)
        if score > best:
            best, kept = score, len(runs)
    runs = runs[:kept]
    if runs:
        # the bases past the last whole seed, while they agree
        a, b, n = runs[-1]
        x, y = (
            np.frombuffer(unit, np.uint8, offset=a + n),
            np.frombuffer(sense, np.uint8, offset=b + n),
        )
        m = min(x.size, y.size)
        gain = np.cumsum(np.where(x[:m] == y[:m], 1, -1)) if m else np.zeros(0, np.int64)
        fallen = np.flatnonzero(np.maximum.accumulate(np.maximum(gain, 0)) - gain >= seed)
        gain = gain[: fallen[0]] if fallen.size else gain
        more = int(gain.argmax()) + 1 if gain.size and gain.max() > 0 else 0
        runs[-1] = (a, b, n + more)
        best += int(gain[more - 1]) if more else 0
    return runs, best


def _line_up(
    unit: Unit, sense: bytes, at: int, start: int, end: int, low: int, high: int
) -> tuple[_Runs, int]:
    """The copy of ``unit`` whose bases ``[at, at + end - start)`` are those of ``sense[start:end]``, grown either way
    from there within ``sense[low:high]``: its matched runs and its score."""
    after, gained = _grow(unit.sequence[at:], sense[start:high], unit.seed)
    before, gained_before = _grow(
        unit.sequence[: at + end - start][::-1], sense[low:end][::-1], unit.seed
    )
    top, last = at + end - start, end
    runs = [(top - a - n, last - b - n, n) for a, b, n in reversed(before)]
    # both hold the stretch they start from: join them there
    a, b, n = runs.pop()
    _, _, m = after[0]
    runs.append((a, b, at + m - a))
    runs += [(at + a, start + b, n) for a, b, n in after[1:]]
    return tuple(runs), gained + gained_before - (end - start)


def _lined_up(
    sequence: bytes, copies: list[Copy], units: list[Unit]
) -> Iterator[tuple[Copy, list[_Piece]]]:
    """The copies of one reference, each with the pieces of it that line up with a unit: one from end to end where the
    unit is near, one for each RNA where only these agree. A copy is looked for between the end of the one before it and
    the first stretch of the next, so that it is never lined up with its neighbour, which may be the closer to the unit.
    It ends at a gap in the assembly, as at a contig's end."""
    size = len(sequence)

    def along(site: Site) -> tuple[int, int]:
        """Where a stretch lies along its own strand."""
        if site.strand == Strand.POS:
            return site.start, site.end
        return size - site.end, size - site.start

    for strand in (Strand.POS, Strand.NEG):
        rows = sorted(
            ((sorted(copy.sites, key=along), copy) for copy in copies if copy.strand == strand),
            key=lambda row: along(row[0][0]),
        )
        sense = sequence if strand == Strand.POS or not rows else reverse_complement(sequence)
        done = 0
        for i, (sites, copy) in enumerate(rows):
            limit = along(rows[i + 1][0][0])[0] if i + 1 < len(rows) else size
            pieces: list[_Piece] = []
            for site in sites:
                start, end = along(site)
                if end <= done:
                    continue
                lined = []
                for unit in units:
                    at = unit.sequence.find(CONSERVED[site.name][1])
                    if at < 0:
                        continue
                    low, high = max(done, start - unit.reach), min(limit, end + unit.reach)
                    before = sense.rfind(unit.gap, low, start)
                    after = sense.find(unit.gap, end, high)
                    low = min(start, low if before < 0 else before + unit.seed)
                    high = high if after < 0 else after
                    runs, score = _line_up(unit, sense, at, start, end, low, high)
                    lined.append((score, _Piece(size, strand, unit, runs)))
                pieces.append(max(lined, key=lambda x: x[0])[1])
                done = pieces[-1].last
            yield copy, pieces


# ---- the genes ----

#: The name of the whole unit's gene, whatever its size in the species.
PRECURSOR = "45S"


@dataclass(frozen=True, slots=True)
class Gene:
    """One gene of one exon that the annotation lacks: an RNA of the genome's ``copy``-th copy of the repeat, or, with
    ``rna`` none, the strand opposite it."""

    ref: str
    start: int
    end: int
    strand: Strand
    rna: str | None
    copy: int

    @property
    def name(self) -> str:
        return f"{self.rna}-rRNA-{self.copy}" if self.rna else f"rRNA-{self.copy}-antisense"

    def gtf(self) -> str:
        """The gene, transcript and exon records."""
        gene = f'gene_id "RIGEL_{self.name}"; gene_name "{self.name}"; gene_type "rRNA"; gene_biotype "rRNA";'
        transcript = f'{gene} transcript_id "RIGEL_{self.name}.1"; transcript_name "{self.name}-201"; transcript_type "rRNA"; transcript_biotype "rRNA";'
        place = f"{self.start + 1}\t{self.end}\t.\t{self.strand.to_str()}\t."
        return "".join(
            f"{self.ref}\tRigel\t{feature}\t{place}\t{attributes}\n"
            for feature, attributes in (
                ("gene", gene),
                ("transcript", transcript),
                ("exon", f"{transcript} exon_number 1;"),
            )
        )


def missing_genes(
    found: dict[Copy, list[_Piece]], exons: Exons, *, sense_only: bool = False
) -> list[Gene]:
    """The genes that the annotation lacks at the genome's copies (:func:`scan_genome`), copy by copy.

    A copy is a row of parts: 18S, 5.8S and 28S, and the spacers around them. A part has a gene where exons lie over its
    middle and over each conserved stretch in it. The middle of an RNA is that of its bases that line up, which lies in no
    insertion. An RNA without a gene gets its own. One gene covers the whole copy where a spacer has none, or where no exon
    runs from the first stretch to the last: a fragment across the end of an RNA then fits none. And one covers the
    opposite strand under the same rule, unless ``sense_only``: without it, leftover probe of a depletion kit passes for
    gDNA, and takes ribosomal RNA with it."""
    return [
        gene
        for number, (copy, pieces) in enumerate(found.items(), 1)
        for gene in _missing_at(copy, pieces, exons, number, sense_only)
    ]


def _missing_at(
    copy: Copy, pieces: list[_Piece], exons: Exons, number: int, sense_only: bool
) -> list[Gene]:
    """The genes that the annotation lacks at one copy, the genome's ``number``-th."""
    extent = (
        min(copy.start, *(piece.extent[0] for piece in pieces)),
        max(copy.end, *(piece.extent[1] for piece in pieces)),
    )
    rnas, middles = {}, {}
    for rna in RNAS:
        held = [
            (*span, piece.matched(*part))
            for piece in pieces
            if (part := piece.unit.parts.get(rna)) and (span := piece.span(*part))
        ]
        if held:
            starts, ends, bases = zip(*held)
            rnas[rna] = span = min(starts), max(ends)
            bases = np.sort(np.concatenate(bases))
            middles[span] = int(bases[bases.size // 2])
    edges = [extent[0], *(x for span in sorted(rnas.values()) for x in span), extent[1]]
    seed = max(piece.unit.seed for piece in pieces)
    spacers = [(a, b) for a, b in zip(edges[::2], edges[1::2]) if b - a >= seed]

    def has_gene(part: tuple[int, int], strand: Strand, new: Iterable = ()) -> bool:
        start, end = part
        middle = middles.get(part, (start + end) // 2)
        places = [(middle, middle + 1)]
        places += [(s.start, s.end) for s in copy.sites if start <= s.start and s.end <= end]
        return all(
            exons.hold(copy.ref, strand, *place)
            or any(a <= place[0] and place[1] <= b for a, b in new)
            for place in places
        )

    def spanned(strand: Strand, new: Iterable = ()) -> bool:
        return copy.spanned(exons, strand) or any(a <= copy.start and copy.end <= b for a, b in new)

    own, other = copy.strand, OPPOSITE[copy.strand]
    lacking = {rna: span for rna, span in rnas.items() if not has_gene(span, own)}
    new = lacking.values()
    genes = [Gene(copy.ref, *span, own, rna, number) for rna, span in lacking.items()]
    if not (spanned(own, new) and all(has_gene(part, own, new) for part in spacers)):
        genes.insert(0, Gene(copy.ref, *extent, own, PRECURSOR, number))
    parts = (*rnas.values(), *spacers)
    if not sense_only and not (spanned(other) and all(has_gene(part, other) for part in parts)):
        genes.append(Gene(copy.ref, *extent, other, None, number))
    return genes


def lacking_rnas(genes: Iterable[Gene]) -> list[str]:
    """The RNAs among missing genes and where they are missing, for each copy that lacks one: ``5.8S and 28S at
    chr21:8,212,581-8,218,941 (+)``."""
    places = []
    for _, lost in groupby((gene for gene in genes if gene.rna in RNAS), key=lambda g: g.copy):
        lost = list(lost)
        *others, last = [gene.rna for gene in lost]
        rnas = f"{', '.join(others)} and {last}" if others else last
        start, end = min(gene.start for gene in lost), max(gene.end for gene in lost)
        places.append(f"{rnas} at {lost[0].ref}:{start + 1:,}-{end:,} ({lost[0].strand.to_str()})")
    return places


def shared_gene(n: int) -> str:
    """The warning where at ``n`` copies 18S and 28S share a gene (:meth:`Exons.share`)."""
    return (
        f"At {counted(n, 'copy', 'copies')} of the ribosomal RNA repeat the annotation has a gene that runs from 18S to 28S, as "
        "the precursor's does, but not one for each of them. Their fragments are counted for that gene and, in a library "
        "without strands, for the one on the opposite strand. For counts of 18S, 5.8S and 28S take that gene out of the "
        "annotation, and 'rigel rrna' adds them all."
    )


def shortfall(record: dict) -> str:
    """The warning, at an index's build and in every run on it, where the copies have the genes of the RNAs but not the
    rest that `rigel rrna` adds, or one gene for several RNAs, from its manifest's record; empty where they have it all."""
    shared = shared_gene(n) if (n := record.get("without_own_genes")) else ""
    places = {
        "without_whole_unit": "over the whole unit, for the precursor with its spacers",
        "without_other_strand": "on the opposite strand, for the antisense probes that a depletion kit leaves behind",
    }
    lacks = [
        f"{counted(record[key], 'has', 'have')} no gene {place}"
        for key, place in places.items()
        if record.get(key)
    ]
    if not lacks:
        return shared
    return (
        f"Of the genome's {counted(record['copies'], 'copy', 'copies')} of the ribosomal RNA repeat, "
        f"{', and '.join(lacks)}. A library of total RNA can hold many such fragments. Without these genes they are counted "
        "as gDNA, and they can take RNA of 18S and 28S with them. 'rigel rrna' adds the genes to the annotation. "
        + shared
    ).strip()


def _check_output(output: Path) -> None:
    """Refuse an output that cannot be written, or would overwrite an existing non-empty file or a Rigel
    run/index product, before the genome is read."""
    from . import outputs

    if output.is_dir():
        raise ValueError(f"The output {output} is a folder. Name the file to write in it.")
    if output.is_symlink() or (output.exists() and not output.is_file()):
        raise ValueError(f"The output {output} is a link or a device. Name a file of its own.")
    if not output.parent.is_dir():
        raise ValueError(f"The output's folder does not exist: {output.parent}")
    if not os.access(output.parent, os.W_OK | os.X_OK):
        raise ValueError(f"The output's folder cannot be written to: {output.parent}")
    outputs.check_export_target(output, allow_overwrite=False)
    outputs.check_foreign_product(output.parent / ".rrna-not-a-run", output)
    parent = output.parent
    if output.name in (
        outputs.LOCK,
        outputs.PENDING,
        outputs.ANNOTATED_BAMS,
        outputs.SUMMARY,
        "manifest.json",
    ) and any(
        (parent / marker).exists() for marker in (outputs.LOCK, outputs.SUMMARY, "manifest.json")
    ):
        raise outputs.OutputConflictError(
            f"{output} is a Rigel run or index product. Choose a different path."
        )


def annotate(
    fasta_file: str | Path,
    gtf_file: str | Path,
    output: str | Path,
    *,
    units: str | Path | None = None,
    sense_only: bool = False,
) -> list[Gene]:
    """Write ``gtf_file`` with the ribosomal genes it lacks added at its end, ready for ``rigel index``, and return them.
    An annotation that lacks none is written as it is."""
    from .outputs import check_inputs, publish

    check_inputs(Path(output), [Path(path) for path in (gtf_file, fasta_file, units) if path])
    _check_output(Path(output))
    known = load_units(units)
    with open_genome(fasta_file) as genome:
        check_annotation(gtf_file, genome.references)
        logger.info("[START] Looking for copies of the ribosomal RNA repeat in %s", fasta_file)
        found = scan_genome(genome, known)
    logger.info("[START] Looking for their genes in %s", gtf_file)
    exons, names = read_annotation(gtf_file, {copy.ref for copy in found})
    genes = missing_genes(found, exons, sense_only=sense_only)
    if any(gene.name in names for gene in genes):
        # the annotation numbers its copies otherwise: go on from its last
        last = max(names.values())
        genes = [replace(gene, copy=gene.copy + last) for gene in genes]

    def write(tmp: Path) -> None:
        opener = gzip.open if str(output).endswith(".gz") else open
        with _opened(gtf_file) as given, opener(tmp, "wb") as out:
            last = b"\n"
            for block in iter(lambda: given.read(1 << 20), b""):
                out.write(block)
                last = block[-1:]
            if last != b"\n":
                out.write(b"\n")
            for gene in genes:
                out.write(gene.gtf().encode())

    publish(output, write)
    for ref in dict.fromkeys(copy.ref for copy in found):
        logger.info(
            "  %s: %s, %s added",
            ref,
            counted(sum(copy.ref == ref for copy in found), "copy", "copies"),
            counted(sum(gene.ref == ref for gene in genes), "gene", "genes"),
        )
    whole = any(len(pieces) == 1 and pieces[0].whole for pieces in found.values())
    _warn(list(found), exons, gtf_file, short=bool(genes) and not whole, units=units)
    if genes:
        message = (
            f"Added {counted(len(genes), 'gene', 'genes')} at {len({gene.copy for gene in genes}):,} of "
            f"{counted(len(found), 'copy', 'copies')}"
        )
    elif found:
        wanted = "every sense gene" if sense_only else "every gene"
        message = f"The annotation already has {wanted} of {counted(len(found), 'copy', 'copies')}, and is unchanged"
    else:
        message = "No copy of the ribosomal RNA repeat was found, and the annotation is unchanged"
    logger.info("[DONE] %s: %s", message, output)
    return genes


def _warn(copies: list[Copy], exons: Exons, gtf_file, *, short: bool, units) -> None:
    """What the user should know of the genome and the annotation beside the genes added."""
    bare = [ref for ref in dict.fromkeys(copy.ref for copy in copies) if ref not in exons.refs]
    if bare:
        logger.warning(
            "%s has no exon on %s, where copies of the repeat lie. Annotations often leave out sequences that are not "
            "placed on a chromosome. If this is a chromosome, the annotation names it differently.",
            gtf_file,
            CONSTANTS.qc.examples(bare),
        )
    turned = [str(copy) for copy in copies if copy.turned(exons)]
    if turned:
        logger.warning(
            "At %s the annotation has an exon on the strand opposite the ribosomal RNA and none on its own (%s). If that "
            "exon is meant to be the ribosomal gene, its strand is wrong: take it out of the annotation, and run this "
            "again. The genes added here are on the right strand.",
            counted(len(turned), "copy", "copies"),
            CONSTANTS.qc.examples(turned, sep="; "),
        )
    if shared := [str(copy) for copy in copies if exons.share(copy)]:
        places = CONSTANTS.qc.examples(shared, sep="; ")
        logger.warning("%s It is at %s.", shared_gene(len(shared)), places)
    if not any({"18S", "28S"} <= {site.rna for site in copy.sites} for copy in copies):
        logger.warning(
            "%s. Ribosomal RNA that is not in the genome has no place of its own to align to. To count it, add the "
            "species' whole unit to the genome FASTA as one more sequence before aligning (GenBank KY962518.1:1-13332 for "
            "human, BK000964.3:1-13403 for mouse), and give 'rigel rrna' and 'rigel index' that same FASTA.",
            "This genome holds the ribosomal RNA repeat only in pieces: in none were both 18S and 28S found"
            if copies
            else "No copy of the ribosomal RNA repeat was found in this genome",
        )
    elif short:
        tried, advice = (
            (
                "given or those Rigel carries",
                "Either every copy in this genome is cut short, or none of the units given is this species' own from the "
                "start of the precursor to its end.",
            )
            if units
            else (
                "Rigel carries, human's and mouse's",
                "For genes of the full length give this species' own unit, from the start of the precursor to its end, "
                "with --units, and start again from the annotation as it was.",
            )
        )
        logger.warning(
            "No copy lines up from end to end with the units %s, so the genes added reach only as far as a copy agrees with "
            "them. %s",
            tried,
            advice,
        )
