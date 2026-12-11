"""The synthetic index builder every structural test starts from.

`build_index` turns a GTF string into a loaded `TranscriptIndex` under a directory, writing a FASTA of known sequence
for the requested references beside it (`write_fasta`, which every test that builds an index writes its genome with),
and `build_test_index` does it in a fresh temporary directory; `write_fasta_sequences` writes a FASTA of given
sequences, as the simulator's tests do; `StandInStore` is the alignable store's surface the
index reads. It lives in its own module rather than in `conftest.py` because it is a plain builder, not a fixture: a
test that needs a bespoke index imports and calls it, and importing a conftest by module name is ambiguous once a
sub-directory has its own.
"""

from __future__ import annotations

import textwrap
from collections.abc import Mapping
from pathlib import Path

from rigel.index import TranscriptIndex


# ---------------------------------------------------------------------------
# Two genes on chr1, one on + and one on - strand.
# Gene A (g1): two transcripts (t1 has 3 exons, t2 has 2 exons)
# Gene B (g2): one transcript (t3 has 2 exons), negative strand
#
# Coordinates (1-based inclusive as in GTF):
#   t1: exons at 100-200, 300-400, 500-600
#   t2: exons at 100-200, 500-600
#   t3: exons at 1000-1100, 1200-1300 (neg strand)

MINI_GTF = textwrap.dedent("""\
    chr1\ttest\texon\t100\t200\t.\t+\t.\tgene_id "g1"; transcript_id "t1"; gene_name "GeneA"; gene_type "protein_coding"; tag "basic";
    chr1\ttest\texon\t300\t400\t.\t+\t.\tgene_id "g1"; transcript_id "t1"; gene_name "GeneA"; gene_type "protein_coding"; tag "basic";
    chr1\ttest\texon\t500\t600\t.\t+\t.\tgene_id "g1"; transcript_id "t1"; gene_name "GeneA"; gene_type "protein_coding"; tag "basic";
    chr1\ttest\texon\t100\t200\t.\t+\t.\tgene_id "g1"; transcript_id "t2"; gene_name "GeneA"; gene_type "protein_coding";
    chr1\ttest\texon\t500\t600\t.\t+\t.\tgene_id "g1"; transcript_id "t2"; gene_name "GeneA"; gene_type "protein_coding";
    chr1\ttest\texon\t1000\t1100\t.\t-\t.\tgene_id "g2"; transcript_id "t3"; gene_name "GeneB"; gene_type "lncRNA";
    chr1\ttest\texon\t1200\t1300\t.\t-\t.\tgene_id "g2"; transcript_id "t3"; gene_name "GeneB"; gene_type "lncRNA";
""")

# Expected 0-based half-open coordinates after GTF parsing:
#   t1: exons (99,200), (299,400), (499,600)
#   t2: exons (99,200), (499,600)
#   t3: exons (999,1100), (1199,1300)


def gtf_introns(gtf_text: str) -> dict[str, list[tuple[int, int]]]:
    """Every transcript's introns in *gtf_text*, 0-based half-open, per reference."""
    exons: dict[tuple[str, str], list[tuple[int, int]]] = {}
    for line in gtf_text.splitlines():
        fields = line.split("\t")
        if len(fields) < 9 or fields[2] != "exon":
            continue
        t_id = fields[8].split('transcript_id "')[1].split('"')[0]
        exons.setdefault((fields[0], t_id), []).append((int(fields[3]) - 1, int(fields[4])))
    introns: dict[str, list[tuple[int, int]]] = {}
    for (ref, _), blocks in exons.items():
        blocks.sort()
        introns.setdefault(ref, []).extend(
            (a[1], b[0]) for a, b in zip(blocks, blocks[1:]) if b[0] > a[1]
        )
    return introns


def write_fasta(
    path: str | Path,
    refs: Mapping[str, int],
    unknown: Mapping[str, list[tuple[int, int]]] | None = None,
    introns: Mapping[str, list[tuple[int, int]]] | None = None,
) -> Path:
    """Write an indexed FASTA of known sequence: each reference is ``ACGT`` repeated to its length.

    A structural test's genome holds no unknown base, so an index built from it observes every base and its
    unobservable set is empty, as a real genome's is outside its gaps. An all-``N`` genome is unobservable end to end.
    *unknown* writes ``N`` over the given ``[start, end)`` runs of a reference, which an index built without a store
    then masks. Each intron ``[s, e)`` of *introns* is given no microhomology (`rigel.index.junction_microhomology`):
    its first base unlike exon 2's first, exon 1's last unlike its own last, so a read crossing it proves its splice,
    as a structural test assumes. In ``ACGT`` repeated, an intron of a length divisible by 4 would otherwise share
    every base with the exon across from it. Returns *path*.
    """
    sequences = {}
    for ref_name, ref_len in refs.items():
        seq = list(("ACGT" * (ref_len // 4 + 1))[:ref_len])
        # Each pair compared across an intron made unlike: the most-compared positions first, each kept or changed to
        # differ from every partner already settled, so every pair ends unlike
        partners: dict[int, set[int]] = {}
        for s, e in (introns or {}).get(ref_name, []):
            for a, b in ((s, e), (s - 1, e - 1)):
                if 0 <= a < ref_len and 0 <= b < ref_len:
                    partners.setdefault(a, set()).add(b)
                    partners.setdefault(b, set()).add(a)
        settled: set[int] = set()
        for a in sorted(partners, key=lambda x: (-len(partners[x]), x)):
            taken = {seq[b] for b in partners[a] & settled}
            if seq[a] in taken:
                free = [x for x in "ACGT" if x not in taken]
                assert free, f"{ref_name}:{a} is compared with all four bases across its introns"
                seq[a] = free[0]
            settled.add(a)
        for start, end in (unknown or {}).get(ref_name, []):
            seq[start:end] = "N" * (end - start)
        sequences[ref_name] = "".join(seq)
    return write_fasta_sequences(path, sequences)


def write_fasta_sequences(path: str | Path, sequences: Mapping[str, str]) -> Path:
    """Write an indexed FASTA of *sequences* (reference name to sequence), 80 bases a line. Returns *path*."""
    import pysam

    path = Path(path)
    with open(path, "w") as f:
        for ref_name, seq in sequences.items():
            f.write(f">{ref_name}\n")
            for i in range(0, len(seq), 80):
                f.write(seq[i : i + 80] + "\n")
    pysam.faidx(str(path))
    return path


def build_index(base, gtf_text: str, refs: Mapping[str, int], unknown=None) -> TranscriptIndex:
    """Build the index of *gtf_text* under *base* (``index/``) over a FASTA of known sequence for *refs*
    (:func:`write_fasta`, ``N`` over *unknown*'s runs), and load it."""
    base = Path(base)
    gtf_path = base / "test.gtf"
    gtf_path.write_text(gtf_text)
    fasta_path = write_fasta(base / "genome.fa", refs, unknown, gtf_introns(gtf_text))
    idx_dir = base / "index"
    TranscriptIndex.build(fasta_path, gtf_path, idx_dir, write_tsv=False)
    return TranscriptIndex.load(idx_dir)


def build_test_index(
    tmp_path_factory, gtf_text, genome_size=2000, name="idx", refs=None, unknown=None
):
    """:func:`build_index` in a fresh temporary directory *name*, over the single ``chr1`` of *genome_size* bp unless
    *refs* (``{reference_name: length}``) names several. The splice-graph matrix needs several: region and boundary ids
    must stay contiguous per reference, and no boundary may cross references."""
    return build_index(
        tmp_path_factory.mktemp(name), gtf_text, refs or {"chr1": genome_size}, unknown
    )


class StandInStore:
    """The public surface of an ``alignable`` store the index reads (`rigel.observable`): ``status``,
    ``chromosomes``, ``read_length_bins``, ``unmappable_regions`` and the provenance attributes, so the suite needs
    neither the package nor a store.

    *zero* gives, per reference and read-length bin, the runs no covering read pair was placed back at — what
    ``AlignableStore.unmappable_regions`` returns at threshold 0 — and every other base is placed back. ``calls``
    records each read, ``(chrom, start, end, read_length)``.
    """

    def __init__(self, chromosomes, *, bins=(100,), zero=None, status="complete"):
        self.chromosomes = {str(k): int(v) for k, v in chromosomes.items()}
        self.read_length_bins = sorted(int(b) for b in bins)
        self.status = status
        self.aligner, self.aligner_version = "star", "2.7.11b"
        self.frag_len_mean, self.frag_len_sd, self.error_rate = 250, 50, 0.01
        self._zero = zero or {}
        self.calls = []

    def unmappable_regions(self, chrom, start, end, read_length, *, threshold=0.0):
        import numpy as np

        if threshold != 0.0:
            raise AssertionError("the index reads the zero set, threshold 0")
        self.calls.append((chrom, start, end, read_length))
        flags = np.zeros(end - start, dtype=bool)
        for s, e in self._zero.get(chrom, {}).get(read_length, ()):
            lo, hi = max(s, start), min(e, end)
            if lo < hi:
                flags[lo - start : hi - start] = True
        edges = np.diff(np.concatenate(([0], flags.astype(np.int8), [0])))
        return [
            (chrom, start + int(a), start + int(b))
            for a, b in zip(np.flatnonzero(edges == 1), np.flatnonzero(edges == -1), strict=True)
        ]


def stand_in_store(monkeypatch, store: StandInStore) -> StandInStore:
    """Make *store* the one the index opens for its unobservable mask, whatever path it is given."""
    import rigel.observable

    monkeypatch.setattr(rigel.observable, "open_alignable_store", lambda path: store)
    return store
