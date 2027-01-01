"""When an alignment proves splicing: a junction's microhomology, read from the genome.

Take an annotated intron [s, e). Its microhomology on the right, h_R, is the longest run with genome[s + i] ==
genome[e + i]: the intron's first bases against exon 2's. On the left, h_L, the longest with genome[s - 1 - i] ==
genome[e - 1 - i]: exon 1's last bases against the intron's last. A read whose block beyond the junction spans k <= h
reference bases on that side is, base for base, also an unspliced read running k bases into the intron, so it proves
no splice. Only the part of a microhomology inside its intron counts: a block that reaches the far exon is no longer
the intron's.
- the scan reads such a hit unspliced when the molecule allows it: one kept block per mate, every other a terminal
  block within its junction's microhomology, the result one molecule along the genome (inward, no longer than the
  longest fragment) that leaves some of each junction's intron unread. A fragment with any evidenced junction was
  spliced, and stays so;
- hits of one template that then read alike (the aligner's two readings) are one hit: a spliced hit over the
  unspliced reading of it, the aligner's own reading over Rigel's, else the fewer mismatches and clipped bases;
- a proven splice keeps out the aligner's twin stopped short of it when every molecule the twin can be splices that
  junction too: the twin's other mate crosses it, or the pair rule joins the twin only through transcripts that pair
  the splice, on the strand its records name; anywhere else both readings stay, for the EM to weigh;
- a block that holds one base inside an intron beyond that run holds the intron's own: a mate whose partner skips the
  intron contradicts it, and a transcript that splices it out explains no gap. NM excuses no base, since it does not
  tell where a mismatch lies;
- any block reaching m bases into a candidate's intron from one of its exons has those bases exonic for that candidate:
  its molecule is spliced there, so they are the m bases across the junction. Each the exon across does not share is a
  mismatch of the read against the candidate (its junction mismatches, priced at the library's own rate:
  `test_hit_sequence.py`), and each it shares is free. Within the microhomology every base is shared, so both readings
  resolve alike. The index holds which of the first 32 bases into the intron are shared on each side (its agreement).

The genome is random but for planted runs, each checked against the definition. The transcripts, 0-based half-open:
- tA (+): [1000,1300) [1500,1800); its intron [1300,1500) has h_L 3, h_R 4, and past h_R its sixth base is shared
  again, by chance;
- tI (+): [2000,2200) [2400,2600), and tI2 (+): [2000,2200) [2500,2700); one donor, two acceptors, h_R 5 at both;
- tD (+): [4000,4300) [7000,7300); its long intron [4300,7000) has h_R 4. tD3 (+) adds [7500,7700) after it, and
  tD4 (+): [3700,3800) [4250,4300) [7000,7300) reaches it through a 50-base exon;
- tK1 (+): [8000,8100) [8300,8500), h_L 3; tK2 (+): [7800,7900) [8297,8500), its intron ending where a read
  within tK1's h_L is read to start;
- tN (+): [8520,8620) [9620,9700) [9800,9990); a 1,000-base intron with h_L 0, then a 100-base one with h_R 5;
- tE (+): [10000,10300) [10500,10503) [13000,13300); a 3-base interior exon, both its junctions with h >= 3 toward it;
- tG (+): [14000,14200) [14230,14430); a 30-base intron at the start of a tandem repeat: h_R 45, past the intron;
- tH (+): [14600,14800) [14840,15040); a 40-base intron with h_L 20 and h_R 20, its two sides meeting;
- tM1 (+): [15100,15200) [15400,15900), its intron h_L 50 and h_R 50; tM2 (+): [15300,15430) [15730,15900), its
  intron h_R 10, starting 30 bases into tM1's exon 2;
- tB (+): [16000,16200) [16204,16400); a 4-base intron at the start of a CA repeat: h_L 0, h_R 96;
- tP (+): [16420,16520) [17600,17800), its 1,080-base intron with h_R 4; tP2 (+): [16420,16524) [17650,17800), its
  donor 4 bases into tP's intron; tP3 (+): [16420,16520) [17610,17800), tP's donor to an acceptor 10 bases on, h_R 5;
- tC (-): [18000,18200) [18400,18600); h_L 2, h_R 5, read on the genome whatever the strand;
- tF (+): [19100,19300) [19304,19500); a 4-base intron inside a 600-base CA repeat: both sides past the storage cap;
- tS (+): [20000,20200) [20400,20410); a 10-base last exon, its intron with h_R 30, which runs past the exon's end;
- tU (+): [21000,21200) [21400,21405) [24200,24400); a 5-base interior exon after an intron with h_R 4;
- tR (+): [25000,25200) [25240,25440); a 40-base intron at the start of a tandem repeat: h_R 50, past the intron;
- tDa (+): [26000,26200) [26400,26600) and tDb (-): [26000,26200) [26400,26700), one junction on both strands, h_R 4;
- tW (+): [27000,27200) [27240,27340) [27540,27800); tH's 40-base intron (h_L 20, h_R 20), then a 200-base one with
  h_R 4;
- tV (+): [28000,28200) [28400,28410) [28600,28800); a 10-base interior exon after an intron with h_R 30, which runs
  past that exon into the next intron;
- tL (+): [2720,2920) [3120,3130) [3330,3530); tV's mirror, a 10-base interior exon before an intron with h_L 30,
  which runs back past that exon into the intron before it;
- tX (+): [29000,29200) [29204,29252) [29292,29500) and tY (-): the same junctions, to 29600; a 4-base intron, then a
  40-base one, no microhomology on either side of either;
- tQ (+): [30000,30200) [30800,30805) [31005,31205); tU's mirror, a 600-base intron with no microhomology, a 5-base
  interior exon, then an intron with h_L 4;
- tZ (+): [31300,31500) [31700,31800) [32700,32900); an intron with h_L 4, a 100-base exon, then a 900-base intron
  with h_R 4.
"""

from __future__ import annotations

import dataclasses

import numpy as np
import pandas as pd
import pysam
import pytest
from _bam_builder import R1_FWD, R1_REV, R2_FWD, R2_REV, SECONDARY, record, write_bam
from _em_harness import dense

from rigel.calibration.region_arrays import RegionArrays
from rigel.config import BamScanConfig, EMConfig, PipelineConfig
from rigel.index import SJ_FEATHER, TranscriptIndex, junction_agreement
from rigel.pipeline import drain_side_buffer, run_pipeline, scan_and_buffer
from rigel.scoring import sequence_log_penalties
from rigel.splice import SpliceType

GENOME = 34_000
REFS = {"chr1": GENOME}
CAP = int(np.iinfo(np.uint8).max)
#: The bases into the intron whose agreement the index holds on each side, a uint32's bits.
AGREEMENT_BITS = np.iinfo(np.uint32).bits

TRANSCRIPTS = [
    ("gA", "tA", "+", [(1000, 1300), (1500, 1800)]),
    ("gI", "tI", "+", [(2000, 2200), (2400, 2600)]),
    ("gI", "tI2", "+", [(2000, 2200), (2500, 2700)]),
    ("gD", "tD", "+", [(4000, 4300), (7000, 7300)]),
    ("gD", "tD3", "+", [(4000, 4300), (7000, 7300), (7500, 7700)]),
    ("gD", "tD4", "+", [(3700, 3800), (4250, 4300), (7000, 7300)]),
    ("gK", "tK1", "+", [(8000, 8100), (8300, 8500)]),
    ("gK", "tK2", "+", [(7800, 7900), (8297, 8500)]),
    ("gN", "tN", "+", [(8520, 8620), (9620, 9700), (9800, 9990)]),
    ("gE", "tE", "+", [(10000, 10300), (10500, 10503), (13000, 13300)]),
    ("gG", "tG", "+", [(14000, 14200), (14230, 14430)]),
    ("gH", "tH", "+", [(14600, 14800), (14840, 15040)]),
    ("gM", "tM1", "+", [(15100, 15200), (15400, 15900)]),
    ("gM", "tM2", "+", [(15300, 15430), (15730, 15900)]),
    ("gB", "tB", "+", [(16000, 16200), (16204, 16400)]),
    ("gP", "tP", "+", [(16420, 16520), (17600, 17800)]),
    ("gP", "tP2", "+", [(16420, 16524), (17650, 17800)]),
    ("gP", "tP3", "+", [(16420, 16520), (17610, 17800)]),
    ("gC", "tC", "-", [(18000, 18200), (18400, 18600)]),
    ("gF", "tF", "+", [(19100, 19300), (19304, 19500)]),
    ("gS", "tS", "+", [(20000, 20200), (20400, 20410)]),
    ("gU", "tU", "+", [(21000, 21200), (21400, 21405), (24200, 24400)]),
    ("gR", "tR", "+", [(25000, 25200), (25240, 25440)]),
    ("gDa", "tDa", "+", [(26000, 26200), (26400, 26600)]),
    ("gDb", "tDb", "-", [(26000, 26200), (26400, 26700)]),
    ("gW", "tW", "+", [(27000, 27200), (27240, 27340), (27540, 27800)]),
    ("gV", "tV", "+", [(28000, 28200), (28400, 28410), (28600, 28800)]),
    ("gL", "tL", "+", [(2720, 2920), (3120, 3130), (3330, 3530)]),
    ("gX", "tX", "+", [(29000, 29200), (29204, 29252), (29292, 29500)]),
    ("gY", "tY", "-", [(29000, 29200), (29204, 29252), (29292, 29600)]),
    ("gQ", "tQ", "+", [(30000, 30200), (30800, 30805), (31005, 31205)]),
    ("gZ", "tZ", "+", [(31300, 31500), (31700, 31800), (32700, 32900)]),
]
#: (s, e) -> the planted (h_L, h_R); None where only one side is planted.
PLANTED = {
    (1300, 1500): (3, 4),
    (2200, 2400): (None, 5),
    (2200, 2500): (None, 5),
    (4300, 7000): (0, 4),
    (8100, 8300): (3, None),
    (8620, 9620): (0, None),
    (9700, 9800): (None, 5),
    (14200, 14230): (0, 45),
    (14800, 14840): (20, 20),
    (15200, 15400): (50, 50),
    (15430, 15730): (None, 10),
    (16200, 16204): (0, 96),
    (16520, 17600): (None, 4),
    (16520, 17610): (None, 5),
    (18200, 18400): (2, 5),
    (19300, 19304): (CAP, CAP),
    (20200, 20400): (None, 30),
    (21200, 21400): (None, 4),
    (25200, 25240): (0, 50),
    (26200, 26400): (None, 4),
    (27200, 27240): (20, 20),
    (27340, 27540): (None, 4),
    (28200, 28400): (None, 30),
    (3130, 3330): (30, None),
    (29200, 29204): (0, 0),
    (29252, 29292): (0, 0),
    (30200, 30800): (0, 0),
    (30805, 31005): (4, None),
    (31500, 31700): (4, None),
    (31800, 32700): (None, 4),
}


def _other(base: str) -> str:
    return "C" if base != "C" else "G"


def _plant_right(seq: list[str], s: int, e: int, h: int) -> None:
    """genome[s + i] = genome[e + i] for i < h, and the next pair differs."""
    seq[s : s + h] = seq[e : e + h]
    seq[s + h] = _other(seq[e + h])


def _plant_left(seq: list[str], s: int, e: int, h: int) -> None:
    """genome[s - 1 - i] = genome[e - 1 - i] for i < h, and the next pair differs."""
    seq[s - h : s] = seq[e - h : e]
    seq[s - 1 - h] = _other(seq[e - 1 - h])


def _genome() -> str:
    seq = list(np.random.default_rng(117).choice(list("ACGT"), GENOME))
    _plant_left(seq, 1300, 1500, 3)
    _plant_right(seq, 1300, 1500, 4)
    seq[1305] = seq[1505]  # past h_R, a base shared by chance
    # one donor's first 5 bases at both acceptors, the 6th unlike either
    for acceptor in (2400, 2500):
        seq[acceptor : acceptor + 5] = seq[2200:2205]
        seq[acceptor + 5] = _other(seq[2205])
    seq[4299] = _other(seq[6999])
    _plant_right(seq, 4300, 7000, 4)
    _plant_left(seq, 8100, 8300, 3)
    seq[8619] = _other(seq[9619])
    _plant_right(seq, 9700, 9800, 5)
    seq[10500:10503] = list("TAC")  # the interior exon, copied to both junctions' far sides
    seq[10300:10303] = seq[10500:10503]
    seq[12997:13000] = seq[10500:10503]
    for i in range(45):  # a tandem repeat of the 30-base intron, read on into exon 2
        seq[14230 + i] = seq[14200 + i]
    seq[14275] = _other(seq[14245])
    seq[14199] = _other(seq[14229])
    # tH's intron: its first 20 bases exon 2's, its last 20 exon 1's
    seq[14800:14820] = seq[14840:14860]
    seq[14820:14840] = seq[14780:14800]
    seq[14860] = _other(seq[14820])
    seq[14779] = _other(seq[14819])
    # tM2's intron first (h_R 10), then tM1's around it (h_L 50, h_R 50), which copies tM2's start unchanged
    _plant_right(seq, 15430, 15730, 10)
    _plant_right(seq, 15200, 15400, 50)
    _plant_left(seq, 15200, 15400, 50)
    seq[16200:16300] = list("CA" * 50)
    seq[16199], seq[16300] = "G", "T"
    _plant_right(seq, 16520, 17600, 4)
    # tP3's acceptor shares tP's intron start one base further: its first 4 bases tP's, the 5th the intron's 5th
    seq[17610:17614] = seq[16520:16524]
    seq[17614] = seq[16524]
    seq[17615] = _other(seq[16525])
    _plant_left(seq, 18200, 18400, 2)
    _plant_right(seq, 18200, 18400, 5)
    seq[19000:19600] = list("CA" * 300)
    _plant_right(seq, 20200, 20400, 30)  # exon 2 is 10 bases: the run reads 20 bases past its end
    _plant_right(seq, 21200, 21400, 4)
    for i in range(50):  # a tandem repeat of the 40-base intron, read on into exon 2
        seq[25240 + i] = seq[25200 + i]
    seq[25290] = _other(seq[25250])
    seq[25199] = _other(seq[25239])
    _plant_right(seq, 26200, 26400, 4)
    # tW's first intron as tH's, its first 20 bases exon 2's and its last 20 exon 1's; its second with h_R 4
    seq[27200:27220] = seq[27240:27260]
    seq[27220:27240] = seq[27180:27200]
    seq[27260] = _other(seq[27220])
    seq[27179] = _other(seq[27219])
    _plant_right(seq, 27340, 27540, 4)
    _plant_right(
        seq, 28200, 28400, 30
    )  # exon 2 is 10 bases: the run reads 20 bases into the next intron
    _plant_left(
        seq, 3130, 3330, 30
    )  # exon 2 is 10 bases: the run reads 20 bases back into the intron before
    _plant_left(seq, 30805, 31005, 4)
    # tX's and tY's junctions, and tQ's first (after its second, which rewrites the 5-base exon), share no base on
    # either side
    for s, e in ((29200, 29204), (29252, 29292), (30200, 30800)):
        seq[s] = _other(seq[e])
        seq[s - 1] = _other(seq[e - 1])
    _plant_left(seq, 31500, 31700, 4)
    _plant_right(seq, 31800, 32700, 4)
    return "".join(seq)


def _definition(genome: str, s: int, e: int) -> tuple[int, int]:
    """The microhomology by its definition, capped at the storage's largest value."""
    left = right = 0
    while left < CAP and genome[s - 1 - left] == genome[e - 1 - left]:
        left += 1
    while right < CAP and genome[s + right] == genome[e + right]:
        right += 1
    return left, right


def _shared(genome: str, s: int, e: int, i: int, side: str) -> bool:
    """Whether the i-th base into intron [s, e) from one side is the base across the junction: from exon 1 ("right"),
    genome[s + i] against exon 2's genome[e + i]; from exon 2 ("left"), genome[e - 1 - i] against exon 1's
    genome[s - 1 - i]."""
    if side == "right":
        return genome[s + i] == genome[e + i]
    return genome[e - 1 - i] == genome[s - 1 - i]


def _agreement(genome: str, s: int, e: int) -> tuple[int, int]:
    """The agreement by its definition, (left, right): bit i set when the i-th base into the intron from that side is
    shared, for the first ``AGREEMENT_BITS``."""
    return tuple(
        sum(1 << i for i in range(AGREEMENT_BITS) if _shared(genome, s, e, i, side))
        for side in ("left", "right")
    )


def _junction_mismatches(genome: str, s: int, e: int, m: int, side: str) -> int:
    """By definition, the bases of a block m bases into intron [s, e) from one side that the exon across does not
    share. Past the first ``AGREEMENT_BITS`` the index holds only the junction's run of shared bases (stored up to its
    cap), so a base there the run does not reach counts as not shared. ``m`` is at most the exon across's length."""
    run = _definition(genome, s, e)[0 if side == "left" else 1]
    return sum(
        not (_shared(genome, s, e, i, side) if i < AGREEMENT_BITS else i < run) for i in range(m)
    )


@pytest.fixture(scope="module")
def built(tmp_path_factory):
    base = tmp_path_factory.mktemp("microhomology")
    genome = _genome()
    fasta = base / "genome.fa"
    fasta.write_text(">chr1\n" + "\n".join(genome[i : i + 80] for i in range(0, GENOME, 80)) + "\n")
    pysam.faidx(str(fasta))
    (base / "test.gtf").write_text(
        "".join(
            f'chr1\tt\texon\t{s + 1}\t{e}\t.\t{strand}\t.\tgene_id "{g}"; transcript_id "{t}";\n'
            for g, t, strand, exons in TRANSCRIPTS
            for s, e in exons
        )
    )
    # tDa and tDb hold one junction on both strands, which the index builds and warns of
    with pytest.warns(RuntimeWarning, match="strand-coincident"):
        TranscriptIndex.build(fasta, base / "test.gtf", base / "index", write_tsv=False)
    with pytest.warns(RuntimeWarning, match="strand-coincident"):
        index = TranscriptIndex.load(base / "index")
    return genome, base / "index", index


@pytest.fixture(scope="module")
def index(built):
    return built[2]


def _t(index, t_id):
    return int(index.t_df.index[index.t_df["t_id"] == t_id][0])


# ── 1. The index ─────────────────────────────────────────────────────────────────────────────────────────────────


def test_the_index_stores_each_junctions_microhomology_as_the_genome_defines_it(built):
    """Every junction's two sides by the definition, the planted ones by value: a micro-intron at the start of a
    tandem repeat is long on one side only, a run may outlast its intron (the index stores the genome's fact), a
    minus-strand junction is read on the genome, and a run past the storage is held at its cap."""
    genome, index_dir, _ = built
    sj = pd.read_feather(index_dir / SJ_FEATHER)
    assert (
        sj["microhomology_left"].dtype == np.uint8 and sj["microhomology_right"].dtype == np.uint8
    )
    stored = {
        (int(s), int(e)): (int(hl), int(hr))
        for s, e, hl, hr in zip(
            sj["start"], sj["end"], sj["microhomology_left"], sj["microhomology_right"], strict=True
        )
    }
    for key, planted in PLANTED.items():
        assert all(p is None or p == x for p, x in zip(planted, stored[key], strict=True)), key
    assert stored == {(s, e): _definition(genome, s, e) for s, e in stored}


def test_the_index_stores_the_bases_beside_each_junction(built):
    """The four runs of bases, each outward from the junction, by the definition; a base that is none of A, C, G and T,
    or past the reference's end, is marked as not known."""
    genome, index_dir, _ = built
    sj = pd.read_feather(index_dir / SJ_FEATHER)
    at = {
        "exon_left": lambda s, e, i: s - 1 - i,
        "intron_left": lambda s, e, i: s + i,
        "intron_right": lambda s, e, i: e - 1 - i,
        "exon_right": lambda s, e, i: e + i,
    }
    for flank, place in at.items():
        assert sj[flank].dtype == np.uint64 and sj[f"{flank}_known"].dtype == np.uint32
        for s, e, bases, known in zip(sj["start"], sj["end"], sj[flank], sj[f"{flank}_known"]):
            for i in range(AGREEMENT_BITS):
                x = place(int(s), int(e), i)
                base = genome[x].upper() if 0 <= x < len(genome) else "N"
                stored = "ACGT"[int(bases) >> 2 * i & 3] if int(known) >> i & 1 else "N"
                assert stored == (base if base in "ACGT" else "N"), (flank, s, e, i)


def test_each_junctions_agreement_is_as_the_genome_defines_it(built):
    """Which of the first 32 bases into each intron are shared with the exon across, on either side, by the definition:
    the microhomology is the run of set bits from the junction, and tA's planted chance agreement past h_R is set."""
    genome, index_dir, _ = built
    sj = pd.read_feather(index_dir / SJ_FEATHER)
    sj["agreement_left"], sj["agreement_right"] = junction_agreement(sj)
    for s, e, hl, hr, al, ar in zip(
        sj["start"],
        sj["end"],
        sj["microhomology_left"],
        sj["microhomology_right"],
        sj["agreement_left"],
        sj["agreement_right"],
        strict=True,
    ):
        s, e = int(s), int(e)
        assert (int(al), int(ar)) == _agreement(genome, s, e), (s, e)
        for run, mask in ((int(hl), int(al)), (int(hr), int(ar))):
            full = (1 << min(run, AGREEMENT_BITS)) - 1
            assert mask & full == full and (run >= AGREEMENT_BITS or not mask >> run & 1)
    right = {
        (int(s), int(e)): int(a) for s, e, a in zip(sj["start"], sj["end"], sj["agreement_right"])
    }
    assert right[1300, 1500] & 0b111111 == 0b101111  # h_R 4, the 5th base unshared, the 6th shared


def test_an_ambiguous_base_matches_nothing(tmp_path):
    """Case is ignored, and a base that is not A, C, G or T ends the run, as an N does, and is shared with nothing; a
    base past the reference's end is shared with nothing either."""
    from rigel.index import junction_sequence

    seq = ["T"] * 40
    seq[6], seq[26] = "G", "C"
    seq[7:10], seq[27:30] = list("RRR"), list("rrr")
    seq[10:14], seq[30:34] = list("ACRY"), list("acry")
    seq[14], seq[34] = "G", "C"
    fasta = tmp_path / "iupac.fa"
    fasta.write_text(">c\n" + "".join(seq) + "\n")
    pysam.faidx(str(fasta))
    found = junction_sequence(fasta, pd.DataFrame({"ref": ["c"], "start": [10], "end": [30]}))
    (left,), (right,) = junction_agreement(found)
    assert (int(found["microhomology_left"][0]), int(found["microhomology_right"][0])) == (0, 2)
    # left: exon 1's 9..6 (R R R G) against the intron's 29..26 (r r r C), then T against T for 5..0, then nothing
    assert int(left) == 0b1111110000
    # right: the intron's 10..14 (A C R Y G) against exon 2's 30..34 (a c r y C), then T against T for 15..19
    assert int(right) == 0b1111100011


# ── 2. A genomic read within the microhomology ───────────────────────────────────────────────────────────────────


def _pair(
    qname,
    f_pos,
    f_cigar,
    r_pos,
    r_cigar="100M",
    *,
    nh=1,
    hi=None,
    secondary=False,
    xs="+",
    nm=0,
    r1_forward=True,
):
    """A forward mate at ``f_pos`` and a reverse mate at ``r_pos``; R1 is the forward one unless ``r1_forward`` is
    false. ``nm`` is the forward mate's."""
    extra = SECONDARY if secondary else 0
    f_flag, r_flag = (R1_FWD, R2_REV) if r1_forward else (R2_FWD, R1_REV)
    f = record(qname, f_flag | extra, f_pos, f_cigar, r_pos, nh=nh, hi=hi, nm=nm, xs=xs)
    r = record(qname, r_flag | extra, r_pos, r_cigar, f_pos, nh=nh, hi=hi, nm=0, xs=xs)
    return [f, r] if r1_forward else [r, f]


def _template(qname, r1s, r2s, *, xs="+"):
    """A template's records: R1's alignments forward and R2's reverse, each (position, CIGAR, NM, secondary), in the
    order given; NH the number of pairs."""
    nh = len(r1s) * len(r2s)
    records = []
    for flag, mates, partner in ((R1_FWD, r1s, r2s[0][0]), (R2_REV, r2s, r1s[0][0])):
        for pos, cigar, nm, secondary in mates:
            records.append(
                record(
                    qname,
                    flag | (SECONDARY if secondary else 0),
                    pos,
                    cigar,
                    partner,
                    nh=nh,
                    nm=nm,
                    xs=xs,
                )
            )
    return records


#: Every buffered row's columns but its fragment id, and the calibration payload's deposits.
ROW_COLUMNS = (
    "splice_type",
    "align_strand",
    "num_hits",
    "ambig_strand",
    "read_length",
    "genomic_footprint",
    "genomic_start",
    "nm",
    "clip",
    "t_indices",
    "frag_lengths",
    "exon_bp",
    "junction_mismatches",
)
DEPOSITS = (
    "region_contained_count",
    "region_start_count",
    "boundary_unspliced_count",
    "boundary_spliced_count",
    "sj_count",
)


def _write_as_given(path, records):
    """The records in the order given, as an aligner writes a template's hits: a collated BAM."""
    header = {
        "HD": {"VN": "1.6", "SO": "unsorted", "GO": "query"},
        "SQ": [{"SN": name, "LN": length} for name, length in REFS.items()],
    }
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for r in records:
            out.write(r)
    return str(path)


def _scan(tmp_path, index, records, *, include_multimap=True, as_given=False, max_frag_length=None):
    """The scan's stats, its payload, and every buffered row's columns; the records sorted by name, or in the order
    given. ``max_frag_length``, when given, is the longest fragment the pair rule allows."""
    path = tmp_path / "reads.bam"
    bam = _write_as_given(path, records) if as_given else write_bam(path, records, REFS)
    scan = BamScanConfig(total_threads=1, include_multimap=include_multimap)
    if max_frag_length is not None:
        scan = dataclasses.replace(scan, max_frag_length=max_frag_length)
    stats, _strand, buffer, payload = scan_and_buffer(bam, index, scan)
    rows = {c: [] for c in ROW_COLUMNS}
    for chunk in buffer.iter_chunks_consuming():
        for c in rows:
            rows[c].extend(int(x) for x in getattr(chunk, c))
    return stats, payload, rows


def _scan_chunks(tmp_path, index, records):
    """The scan's stats and its buffered chunks, consumed."""
    bam = write_bam(tmp_path / "chunks.bam", records, REFS)
    stats, _strand, buffer, _payload = scan_and_buffer(bam, index, BamScanConfig(total_threads=1))
    return stats, list(buffer.iter_chunks_consuming())


def _unit_terms(index, chunks, eps):
    """The candidates' terms of the one unit the chunks hold, scored by the shipped scorer and router at mismatch rate
    ``eps``: {transcript: log-likelihood}."""
    from test_multimapper_places import _Buffer, _live_fl

    from rigel.estimator import AbundanceEstimator
    from rigel.routing import FragmentRouter
    from rigel.scoring import build_scorer
    from rigel.stats import PipelineStats
    from rigel.strand_model import StrandModel, StrandModels

    mismatch, clip = sequence_log_penalties(eps)
    scorer = build_scorer(
        StrandModels(exonic_spliced=StrandModel(pos_pos=20)),
        _live_fl(),
        _live_fl(),
        index,
        mismatch_log_penalty=mismatch,
        clip_log_penalty=clip,
    )
    estimator = AbundanceEstimator(index.num_transcripts, em_config=EMConfig(seed=1))
    em = FragmentRouter(scorer, estimator, PipelineStats(), index).route(_Buffer(chunks), 1_000_000)
    assert em.n_units == 1
    return dict(zip(em.t_indices.tolist(), dense(em.log_liks).tolist()))


def _deposits(payload):
    return {name: np.asarray(getattr(payload, name)).tolist() for name in DEPOSITS}


#: (R1's CIGAR, its position, R2's position, the rewritten fragment's start and footprint): every terminal block
#: within its side's microhomology (its reference span counted: a deletion inside it, and not an insertion), the
#: molecule spanning tA's 200-base intron.
UNEVIDENCED = {
    "right_block": ("97M200N3M", 1203, 1600, 1203, 497),
    "right_block_with_a_deletion": ("96M200N1M1D2M", 1204, 1600, 1204, 496),
    "right_block_with_an_insertion": ("94M200N2M2I2M", 1206, 1600, 1206, 494),
    "left_block": ("3M200N97M", 1297, 1650, 1497, 253),
}
#: One base past the microhomology on the same side: the unspliced reading needs a mismatch. A deletion counts in the
#: reference span though the aligned bases do not reach past h.
EVIDENCED = {
    "right_block": ("95M200N5M", 1205, 1600),
    "right_block_with_a_deletion": ("96M200N2M1D2M", 1204, 1600),
    "left_block": ("4M200N96M", 1296, 1650),
}


@pytest.mark.parametrize("case", sorted(UNEVIDENCED))
def test_a_read_within_the_microhomology_is_read_unspliced_and_certifies_nothing(
    index, tmp_path, case
):
    """k <= h on either side, a deletion inside the block counted in its reference span: the hit is read unspliced,
    its blocks rewritten, so it trains no strand, deposits on no junction, and gDNA may explain it."""
    cigar, f_pos, r_pos, start, footprint = UNEVIDENCED[case]
    stats, payload, rows = _scan(tmp_path, index, _pair(case, f_pos, cigar, r_pos))
    assert stats.n_fragments == 1
    assert rows["splice_type"] != [SpliceType.SPLICED_ANNOT]
    assert (rows["genomic_start"], rows["genomic_footprint"]) == ([start], [footprint])
    assert int(payload.sj_count.sum()) == 0 and stats.n_census_spliced_annot == 0
    assert stats.n_strand_trained == 0


@pytest.mark.parametrize("r1_forward", [True, False])
@pytest.mark.parametrize(
    "spliced,contiguous,footprint",
    [
        ((890, "100M", 1297, "3M200N97M"), (890, "100M", 1497, "100M"), 707),
        ((1204, "96M200N4M", 1810, "100M"), (1204, "100M", 1810, "100M"), 706),
    ],
)
def test_microhomology_past_a_gene_end(index, tmp_path, spliced, contiguous, footprint, r1_forward):
    """tA holds the junction but ends before the far mate. The contiguous molecule needs no holder."""
    written = _pair("fragment", *spliced, r1_forward=r1_forward)
    plain = _pair("fragment", *contiguous, r1_forward=r1_forward)
    stats, payload, rows = _scan(tmp_path, index, written, max_frag_length=footprint)
    _, expected, expected_rows = _scan(tmp_path, index, plain, max_frag_length=footprint)
    assert stats.n_placed_unique == 1
    assert stats.n_hits_rejected_unsupported == stats.n_withheld_unannotated_splice == 0
    assert rows["genomic_footprint"] == [footprint]
    assert rows == expected_rows and payload.qc == expected.qc
    for name in DEPOSITS:
        np.testing.assert_array_equal(getattr(payload, name), getattr(expected, name))


@pytest.mark.parametrize(
    "start,cigar,limit",
    [(1296, "4M200N96M", 1000), (1297, "3M200N97M", 706)],
    ids=["past_microhomology", "contiguous_too_long"],
)
def test_no_contiguous_molecule_past_a_gene_end(index, tmp_path, start, cigar, limit):
    records = _pair("fragment", 890, "100M", start, cigar)
    stats, _, _ = _scan(tmp_path, index, records, max_frag_length=limit)
    assert stats.n_fragments == 0
    assert stats.n_hits_rejected_unsupported == stats.n_withheld_unannotated_splice == 1


@pytest.mark.parametrize("r1_forward", [True, False])
@pytest.mark.parametrize("clipped_first", [True, False])
@pytest.mark.parametrize(
    "spliced,contiguous,mate",
    [
        ((1207, "3S93M200N4M", 1810, "100M"), (1204, "100M", 1810, "100M"), "forward"),
        ((1207, "3S93=200N4=", 1810, "100M"), (1204, "1X99=", 1810, "100M"), "forward"),
        ((890, "100M", 1297, "3M200N94M3S"), (890, "100M", 1497, "100M"), "reverse"),
    ],
)
def test_gene_end_clipped_copy_is_one_placement(
    index, tmp_path, spliced, contiguous, mate, clipped_first, r1_forward
):
    """Walking back the 5' clip of the rescued reading gives the complete alignment already present."""
    clipped = _pair("copy", *spliced, nh=2, hi=2, r1_forward=r1_forward, secondary=True)
    full = _pair("copy", *contiguous, nh=2, hi=1, r1_forward=r1_forward)
    # The mismatch is in the part the second reading clips away. Preserve the full evidence.
    full[int((mate == "forward") != r1_forward)].set_tag("NM", 1)
    alone, _, _ = _scan(tmp_path, index, clipped)
    assert alone.n_placed_unique == 1 and alone.n_hits_rejected_unsupported == 0
    records = clipped + full if clipped_first else full + clipped
    stats, payload, rows = _scan(tmp_path, index, records, as_given=True)
    _, expected, original = _scan(tmp_path, index, full)
    assert stats.n_placed_unique == 1 and stats.n_placed_multimapping == 0
    assert stats.n_hits_rejected_unsupported == 0
    assert rows == original and rows["nm"] == [1] and rows["clip"] == [0]
    for name in DEPOSITS:
        np.testing.assert_array_equal(getattr(payload, name), getattr(expected, name))
    unique, _, _ = _scan(tmp_path, index, records, include_multimap=False)
    assert unique.n_placed_unique == 1 and unique.n_excluded_by_option == 0


@pytest.mark.parametrize(
    "f_pos,cigar,whole",
    [
        (1207, "3S93M200N4M", 1205),  # a different start
        (1207, "3S90M1D1I2M200N4M", 1204),  # same extent, different query alignment
        (1204, "96M200N1M3S", 1204),  # the fragment rule does not extend the 3' end
    ],
)
def test_gene_end_clipped_readings_stay_distinct(index, tmp_path, f_pos, cigar, whole):
    records = _pair("two", whole, "100M", 1810, nh=2, hi=1)
    records += _pair("two", f_pos, cigar, 1810, nh=2, hi=2, secondary=True)
    stats, _, _ = _scan(tmp_path, index, records)
    assert stats.n_placed_multimapping == 1 and stats.n_placed_unique == 0
    assert stats.n_hits_rejected_unsupported == 0


@pytest.mark.parametrize("r1_forward", [True, False])
@pytest.mark.parametrize("clipped_first", [True, False])
@pytest.mark.parametrize(
    "spliced,contiguous",
    [
        ((1207, "3S93M200N4M", 1630, "100M"), (1204, "100M", 1630, "100M")),
        ((1080, "100M", 1297, "3M200N94M3S"), (1080, "100M", 1497, "100M")),
    ],
)
def test_supported_clipped_reading_keeps_its_placement(
    index, tmp_path, spliced, contiguous, clipped_first, r1_forward
):
    """Both mates fit tA. Its established clipped reading stays distinct from the full placement."""
    clipped = _pair("inside", *spliced, nh=2, hi=2, r1_forward=r1_forward, secondary=True)
    full = _pair("inside", *contiguous, nh=2, hi=1, r1_forward=r1_forward)
    records = clipped + full if clipped_first else full + clipped
    stats, _, _ = _scan(tmp_path, index, records, as_given=True)
    assert stats.n_placed_multimapping == 1 and stats.n_placed_unique == 0
    assert stats.n_hits_rejected_unsupported == 0
    unique, _, _ = _scan(tmp_path, index, records, include_multimap=False)
    assert unique.n_placed_unique == 0 and unique.n_excluded_by_option == 1


@pytest.mark.parametrize("case", sorted(EVIDENCED))
def test_one_base_past_the_microhomology_the_read_stays_spliced(index, tmp_path, case):
    cigar, f_pos, r_pos = EVIDENCED[case]
    stats, payload, rows = _scan(tmp_path, index, _pair(case, f_pos, cigar, r_pos))
    assert rows["splice_type"] == [SpliceType.SPLICED_ANNOT]
    assert int(payload.sj_count.sum()) == 1 and stats.n_strand_trained == 1


@pytest.mark.parametrize(
    ("cigar", "f_pos", "unspliced"),
    [("95M200N5M", 18105, True), ("94M200N6M", 18106, False)],
    ids=["within_h", "past_h"],
)
def test_a_minus_strand_junction_reads_its_microhomology_on_the_genome(
    index, tmp_path, cigar, f_pos, unspliced
):
    """tC is on the minus strand, its h_R 5 read on the genome: 5 bases into its second exon are read unspliced, 6
    stay spliced."""
    rows = _scan(tmp_path, index, _pair("minus", f_pos, cigar, 18450, xs="-"))[2]
    assert (rows["splice_type"] != [SpliceType.SPLICED_ANNOT]) == unspliced


# ── 3. Geometry is evidence ─────────────────────────────────────────────────────────────────────────────────────


def test_the_partner_decides_whether_a_short_block_can_be_unspliced(index, tmp_path):
    """R1 ends 3 bases into tD's second exon, within h_R. With R2 in the second exon, across the 2,700-base intron,
    no unspliced molecule holds the pair, so the splice is proven; with R2 in the intron, the pair is one molecule."""
    far = _scan(tmp_path, index, _pair("far", 4203, "97M2700N3M", 7150))[2]
    near = _scan(tmp_path, index, _pair("near", 4203, "97M2700N3M", 4400))[2]
    assert far["splice_type"] == [SpliceType.SPLICED_ANNOT]
    assert near["splice_type"] != [SpliceType.SPLICED_ANNOT]


@pytest.mark.parametrize("past_h", [False, True])
def test_a_mate_that_holds_a_base_of_the_intron_contradicts_its_transcript(index, tmp_path, past_h):
    """R1 runs into tD's long intron, R2 lies in its last exon, 2,700 bases on: past the longest fragment, so only a
    supporting transcript makes one molecule of them. Within h_R 4 tD does, and cuts the intron. One base further R1
    holds a base that tD's molecule spliced out, so tD supports no path and the pair is no molecule."""
    stats = _scan(tmp_path, index, _pair("deep", 4205 if past_h else 4204, "100M", 7100))[0]
    assert stats.n_fragments == int(not past_h)
    assert stats.n_hits_rejected_length == int(past_h)


def test_an_interior_short_block_stays_spliced(index, tmp_path):
    """A 3-base block between a short and a long intron, within the microhomology on both: it is not terminal, so
    no one kept block per mate reads the mate unspliced."""
    rows = _scan(tmp_path, index, _pair("interior", 10250, "50M200N3M2497N47M", 13100))[2]
    assert rows["splice_type"] == [SpliceType.SPLICED_ANNOT]


@pytest.mark.parametrize(("k", "unspliced"), [(25, True), (30, False), (35, False)])
def test_a_block_that_reaches_the_far_exon_is_not_within_the_microhomology(
    index, tmp_path, k, unspliced
):
    """tG's 30-base intron repeats at the start of exon 2, h_R 45. A block of k <= 29 bases into exon 2 is read k
    bases into the intron, and tG holds the fragment with every base exonic. A block of 30 or more, read unspliced,
    would cover the whole intron and reach exon 2: no longer the intron's bases, so the read stays spliced."""
    stats, payload, rows = _scan(tmp_path, index, _pair("tandem", 14105, f"95M30N{k}M", 14300))
    if not unspliced:
        assert rows["splice_type"] == [SpliceType.SPLICED_ANNOT]
        assert int(payload.sj_count.sum()) == 1
        return
    assert rows["splice_type"] == [SpliceType.SPLICED_IMPLICIT]
    t_g = rows["t_indices"].index(_t(index, "tG"))
    assert rows["exon_bp"][t_g] == rows["read_length"][0] == 95 + k + 100
    assert rows["frag_lengths"][t_g] == 14400 - 14105 - 30


@pytest.mark.parametrize(("k", "unspliced"), [(15, True), (20, False)])
def test_two_mates_read_unspliced_leave_some_of_the_intron_unread(index, tmp_path, k, unspliced):
    """tH's 40-base intron has h_L 20 and h_R 20. R1 reaches k bases into exon 2 and R2 k bases back into exon 1,
    both within. At k = 15 the two unspliced readings leave 10 intron bases between them, and tH holds the fragment
    with every base exonic; at k = 20 they would meet across the whole intron, so the pair stays spliced."""
    f_pos, r_pos = 14800 - (100 - k), 14800 - k
    records = _pair("meet", f_pos, f"{100 - k}M40N{k}M", r_pos, f"{k}M40N{100 - k}M")
    rows = _scan(tmp_path, index, records)[2]
    if not unspliced:
        assert rows["splice_type"] == [SpliceType.SPLICED_ANNOT]
        return
    assert rows["splice_type"] == [SpliceType.SPLICED_IMPLICIT]
    t_h = rows["t_indices"].index(_t(index, "tH"))
    assert rows["exon_bp"][t_h] == 200
    assert rows["frag_lengths"][t_h] == (14840 + 100 - k) - f_pos - 40


@pytest.mark.parametrize("with_twin", [False, True], ids=["alone", "with_twin"])
def test_a_mate_that_reads_the_intron_itself_unsplices_the_pair(index, tmp_path, with_twin):
    """R1 runs 15 bases into tH's exon 2, within h_R 20; R2 is written contiguous over the whole 40-base intron and on
    into exon 2. R2 reads intron bases past the microhomology: the intron itself, so the pair is one unspliced
    molecule (gDNA, or RNA that kept its intron), read unspliced, and with the aligner's contiguous R1 one hit."""
    r1s = [(14715, "85M40N15M", 0, False)] + ([(14715, "100M", 0, True)] if with_twin else [])
    stats, payload, rows = _scan(
        tmp_path, index, _template("intron", r1s, [(14790, "100M", 0, False)]), as_given=True
    )
    assert (stats.n_placed_unique, stats.n_placed_multimapping) == (1, 0)
    assert rows["splice_type"] != [SpliceType.SPLICED_ANNOT]
    assert (rows["genomic_start"], rows["genomic_footprint"]) == ([14715], [175])
    assert int(payload.sj_count.sum()) == 0 and stats.n_strand_trained == 0


@pytest.mark.parametrize(
    ("block", "rows_expected"),
    [
        (("inside_left", 14203, "97S3M", 14300, "100M"), ("tG", 14203, 197)),
        (("inside_right", 14650, "100M", 14830, "3M97S"), ("tH", 14650, 183)),
    ],
    ids=["left", "right"],
)
def test_a_block_inside_the_intron_borrows_no_microhomology(index, tmp_path, block, rows_expected):
    """A mate's 3 aligned bases sit inside an intron, away from the exon they would continue: R1's 3 to 6 bases into
    tG's (its partner in exon 2), or R2's 7 to 10 bases before the end of tH's (its partner in exon 1, h_L 20). Only a
    block reaching from the exon reads its intron bases as the next exon's: the intron is not cut from the mate gap,
    the fragment is unspliced, its length its blocks' extent along the genome, and the 3 bases are the transcript's
    overhang, no junction mismatch."""
    qname, f_pos, f_cigar, r_pos, r_cigar = block
    rows = _scan(tmp_path, index, _pair(qname, f_pos, f_cigar, r_pos, r_cigar))[2]
    assert rows["splice_type"] == [SpliceType.UNSPLICED]
    t_id, start, length = rows_expected
    assert rows["genomic_start"] == [start]
    assert set(rows["frag_lengths"]) == {length}
    assert set(rows["junction_mismatches"]) == {0}
    t = rows["t_indices"].index(_t(index, t_id))
    assert rows["exon_bp"][t] == rows["read_length"][0] - 3 == 100


def test_a_long_block_inside_the_intron_cuts_nothing(index, tmp_path):
    """R1's 40 bases sit 5 bases inside tM1's intron, which has h_R 50, R2 in exon 2. The mate gap begins 45 bases
    into the intron, within h_R, but R1 does not reach from exon 1: the intron is not cut from the gap, and every
    candidate's length is the blocks' extent along the genome."""
    rows = _scan(tmp_path, index, _pair("inside_long", 15205, "40M", 15420, "100M"))[2]
    assert rows["splice_type"] == [SpliceType.UNSPLICED]
    assert set(rows["frag_lengths"]) == {15520 - 15205}


@pytest.mark.parametrize(
    ("r_pos", "unspliced"), [(5103, True), (5104, False)], ids=["1000", "1001"]
)
@pytest.mark.parametrize("cigar", ["97M2700N3M", "2S95M2700N3M"], ids=["unclipped", "clipped"])
def test_the_unspliced_molecule_is_held_to_the_longest_fragment(
    index, tmp_path, cigar, r_pos, unspliced
):
    """R1 runs 3 bases into tD's exon 2, its read starting at 4203 (a soft clip counted), R2 inside the intron. Read
    unspliced, the molecule is 1,000 bases or 1,001: the first is the longest fragment and is read unspliced; the
    second is no molecule along the genome, and none with the splice either, which removes R2's own bases."""
    f_pos = 4203 + (2 if cigar.startswith("2S") else 0)
    stats, _payload, rows = _scan(tmp_path, index, _pair("longest", f_pos, cigar, r_pos))
    assert rows["splice_type"] == ([SpliceType.UNSPLICED] if unspliced else [])
    assert stats.n_hits_rejected_contradictory == int(not unspliced)


# ── 4. The aligner's two readings are one hit ───────────────────────────────────────────────────────────────────


@pytest.mark.parametrize("spliced_first", [True, False], ids=["spliced_first", "unspliced_first"])
def test_the_aligners_two_readings_of_one_template_are_one_hit(index, tmp_path, spliced_first):
    """The aligner reports the template spliced (3 bases into exon 2) and contiguous (3 bases into the intron), NH 2.
    Read unspliced, the spliced hit is the contiguous one, so the template is unique: one row, NH 1, tallied as the
    contiguous reading alone is."""
    readings = [("97M200N3M", 1), ("100M", 2)]
    if not spliced_first:
        readings.reverse()
    records = []
    for k, (cigar, hi) in enumerate(readings):
        records += _pair("twin", 1203, cigar, 1600, nh=2, hi=hi, secondary=k > 0)
    stats, payload, rows = _scan(tmp_path, index, records, as_given=True)
    assert (stats.n_placed_unique, stats.n_placed_multimapping) == (1, 0)
    assert rows["num_hits"] == [1] and rows["splice_type"] != [SpliceType.SPLICED_ANNOT]
    alone = _scan(tmp_path, index, _pair("alone", 1203, "100M", 1600))
    assert rows == alone[2] and payload.qc == alone[1].qc


@pytest.mark.parametrize("include_multimap", [True, False], ids=["multimap", "no_multimap"])
@pytest.mark.parametrize("spliced_first", [True, False], ids=["spliced_first", "unspliced_first"])
def test_a_spliced_hit_its_partner_proves_keeps_its_unspliced_twin_out(
    index, tmp_path, spliced_first, include_multimap
):
    """R1 runs 4 bases into tD's second exon, within h_R, its partner across the 2,700-base intron: the
    geometry proves the splice. The aligner also writes R1 contiguous, 4 bases into the intron, which only tD's path
    makes short enough to pair. The two hits read alike: the spliced one is kept, unique, with or without
    multimappers."""
    readings = [("96M2700N4M", 1), ("100M", 2)]
    if not spliced_first:
        readings.reverse()
    records = []
    for k, (cigar, hi) in enumerate(readings):
        records += _pair("proven", 4204, cigar, 7150, nh=2, hi=hi, secondary=k > 0)
    stats, payload, rows = _scan(
        tmp_path, index, records, include_multimap=include_multimap, as_given=True
    )
    placed = (stats.n_placed_unique, stats.n_placed_multimapping, stats.n_excluded_by_option)
    assert placed == (1, 0, 0)
    assert rows["splice_type"] == [SpliceType.SPLICED_ANNOT] and rows["num_hits"] == [1]
    assert int(payload.sj_count.sum()) == 1 and stats.n_strand_trained == 1


#: A spliced R1 its partner proves (across tD's 2,700-base intron) and the aligner's R1 stopped short of that
#: junction, which only the microhomology lets an annotated path pair: (R1's two alignments, R2's, the junctions).
STOPPED_SHORT = {
    # the partner mate spliced too, at an evidenced junction
    "spliced_partner": (
        [(4204, "96M2700N4M", 0, False), (4204, "100M", 0, True)],
        [(7250, "50M200N50M", 0, False)],
        2,
    ),
    # R1 crosses an evidenced junction before the short block
    "two_junctions": (
        [(3754, "46M450N50M2700N4M", 0, False), (3754, "46M450N54M", 0, True)],
        [(7150, "100M", 0, False)],
        2,
    ),
    # R1's block is past h_R 4, and the aligner's other reading stops at h_R and clips the rest
    "soft_clipped": (
        [(4206, "94M2700N6M", 0, False), (4206, "98M2S", 0, True)],
        [(7150, "100M", 0, False)],
        1,
    ),
    # 3 bases, within h_R
    "within_h": (
        [(4203, "97M2700N3M", 0, False), (4203, "100M", 0, True)],
        [(7150, "100M", 0, False)],
        1,
    ),
}


@pytest.mark.parametrize("twin_primary", [False, True], ids=["spliced_primary", "twin_primary"])
@pytest.mark.parametrize("spliced_first", [True, False], ids=["spliced_first", "twin_first"])
@pytest.mark.parametrize("case", sorted(STOPPED_SHORT))
def test_a_proven_splice_keeps_out_its_twin_stopped_short(
    index, tmp_path, case, spliced_first, twin_primary
):
    """The aligner writes R1 across tD's long intron, its partner past it, and again stopped short inside the intron,
    within h_R 4. The twin as written is no molecule along the genome, and only transcripts holding tD's junction pair
    it: the partner, 2,700 bases on, proves the splice. So the template is one spliced placement whichever reading the
    aligner wrote first or made primary: unique, its junctions tallied and its strand trained."""
    r1s, r2s, n_junctions = STOPPED_SHORT[case]
    if twin_primary:
        r1s = [(pos, cigar, nm, not secondary) for pos, cigar, nm, secondary in r1s]
    if not spliced_first:
        r1s = r1s[::-1]
    stats, payload, rows = _scan(tmp_path, index, _template(case, r1s, r2s), as_given=True)
    assert (stats.n_placed_unique, stats.n_placed_multimapping) == (1, 0)
    assert rows["splice_type"] == [SpliceType.SPLICED_ANNOT] and rows["num_hits"] == [1]
    assert int(payload.sj_count.sum()) == n_junctions and stats.n_strand_trained == 1


#: A spliced R1 and the aligner's R1 stopped short of its junction, with R2 nearby, so the stopped reading is one
#: molecule along the genome: (R1's two alignments, R2's). The sequence may favour either reading (a mismatch, a
#: clipped base), but no splice is proven where both readings are one molecule, so both stay and the EM weighs them.
ONE_MOLECULE = {
    # the read's 5th base past tA's junction matches exon 2, not the intron: a sequencing error at h_R + 1 in a
    # genomic read reads exactly so, and the aligner's contiguous reading clips it
    "clip_past_h": (
        [(1205, "95M200N5M", 0, False), (1205, "99M1S", 0, True)],
        [(1600, "100M", 0, False)],
    ),
    # two mismatches on the spliced reading against three clipped bases on the contiguous one
    "mismatches_against_clips": (
        [(1205, "95M200N5M", 2, False), (1205, "97M3S", 0, True)],
        [(1600, "100M", 0, False)],
    ),
    # tC's left side: R2 starts 3 bases into exon 1, past h_L 2; contiguous, 3 bases before exon 2, with the mismatch on
    # either reading
    "past_h_spliced_mismatch": (
        [(18050, "100M", 0, False)],
        [(18197, "3M200N97M", 1, False), (18397, "100M", 0, True)],
    ),
    "past_h_stopped_mismatch": (
        [(18050, "100M", 0, False)],
        [(18197, "3M200N97M", 0, False), (18397, "100M", 1, True)],
    ),
}


@pytest.mark.parametrize("case", sorted(ONE_MOLECULE))
def test_a_twin_that_is_one_molecule_stays(index, tmp_path, case):
    """Where the aligner's stopped reading is one molecule along the genome, nothing but the read's own bases
    distinguishes the two readings, and weighing them is the EM's, not the scan's: both hits stay, as the aligner wrote
    them."""
    r1s, r2s = ONE_MOLECULE[case]
    xs = "-" if r1s[0][0] > 18000 else "+"
    stats, _payload, rows = _scan(tmp_path, index, _template(case, r1s, r2s, xs=xs), as_given=True)
    assert (stats.n_placed_unique, stats.n_placed_multimapping) == (0, 1)
    assert rows["num_hits"] == [2, 2]


@pytest.mark.parametrize("twin_first", [True, False], ids=["twin_first", "spliced_first"])
@pytest.mark.parametrize("nm", [0, 1])
def test_a_twin_that_claims_the_splice_through_its_other_mate_is_kept_out(
    index, tmp_path, twin_first, nm
):
    """R1 crosses tC's junction 50 bases each side; R2 starts 2 bases into exon 1 (within h_L 2), and the aligner also
    writes it contiguous, 2 bases before exon 2. That twin still claims the splice through R1: it is the same splice
    with an overhanging mate, and one spliced placement stays."""
    r2s = [(18198, "2M200N98M", 0, False), (18398, "100M", nm, True)]
    if twin_first:
        r2s = r2s[::-1]
    stats, payload, rows = _scan(
        tmp_path,
        index,
        _template("claim", [(18150, "50M200N50M", 0, False)], r2s, xs="-"),
        as_given=True,
    )
    assert (stats.n_placed_unique, stats.n_placed_multimapping) == (1, 0)
    assert rows["splice_type"] == [SpliceType.SPLICED_ANNOT]
    assert int(payload.sj_count.sum()) == 1


def test_a_twin_reading_the_whole_intron_while_its_partner_splices_it_is_kept_out(index, tmp_path):
    """tG's 30-base intron repeats into exon 2, so R1 reads alike across it (35 bases into exon 2, past h_R) and
    contiguous over the whole of it. R2 crosses the junction too, 20 bases into exon 1, past h_L 0: the contiguous R1
    with that R2 is no molecule, one mate holding the intron and the other splicing it out. One spliced placement."""
    r1s = [(14135, "65M30N35M", 0, False), (14135, "100M", 0, True)]
    stats, payload, rows = _scan(
        tmp_path, index, _template("whole", r1s, [(14180, "20M30N80M", 0, False)]), as_given=True
    )
    assert (stats.n_placed_unique, stats.n_placed_multimapping) == (1, 0)
    assert rows["splice_type"] == [SpliceType.SPLICED_ANNOT]
    assert int(payload.sj_count.sum()) == 1


def test_a_twin_its_own_splice_makes_one_molecule_stays(index, tmp_path):
    """R1 crosses tN's 1,000-base intron, then its 100-base one by 5 bases, within h_R 5; the aligner also writes R1
    stopped 5 bases into the short intron, R2 in the last exon. The twin as written still skips the long intron, so
    it is one molecule, 345 bases with the short intron kept: a reading of its own, and both hits stay."""
    r1s = [(8605, "15M1000N80M100N5M", 0, False), (8605, "15M1000N85M", 0, True)]
    stats, _payload, rows = _scan(
        tmp_path, index, _template("own_skip", r1s, [(9850, "100M", 0, False)]), as_given=True
    )
    assert (stats.n_placed_unique, stats.n_placed_multimapping) == (0, 1)
    assert rows["num_hits"] == [2, 2]


def test_a_twin_another_transcript_pairs_stays(index, tmp_path):
    """R1 runs 4 bases into tP's exon 2, within h_R 4, its partner 1,080 bases on; the aligner also writes R1 stopped
    4 bases into tP's intron, no molecule as written. tP2's donor is those 4 bases on, and tP2 pairs the stopped
    reading across its own intron: a transcript of its own, so both hits stay."""
    r1s = [(16424, "96M1080N4M", 0, False), (16424, "100M", 0, True)]
    stats = _scan(
        tmp_path, index, _template("alt_donor", r1s, [(17680, "100M", 0, False)]), as_given=True
    )[0]
    assert (stats.n_placed_unique, stats.n_placed_multimapping) == (0, 1)


def test_a_twin_read_unspliced_is_no_twin_of_the_splice(index, tmp_path):
    """R1 runs 5 bases into tA's exon 2, past h_R 4, and the aligner also writes it clipped at the junction; R2
    starts 3 bases into exon 1, within h_L 3. With the clipped R1 the pair reads unspliced, one molecule (tA holds it
    across its mate gap): a reading of its own, which no longer claims its written junction, and only R1's 5 bases
    distinguish it from the splice. Both stay, for the EM to weigh."""
    r1s = [(1205, "95M200N5M", 0, False), (1205, "95M5S", 0, True)]
    stats, _payload, rows = _scan(
        tmp_path, index, _template("retracted", r1s, [(1297, "3M200N97M", 0, False)]), as_given=True
    )
    assert (stats.n_placed_unique, stats.n_placed_multimapping) == (0, 1)
    assert sorted(rows["splice_type"]) == [SpliceType.SPLICED_ANNOT, SpliceType.SPLICED_IMPLICIT]


def test_a_twin_paired_only_through_a_microhomology_is_kept_out(index, tmp_path):
    """The same reads, R2 now at [17612,17642), inside tP2's intron. tP3 pairs the stopped reading only through its
    own acceptor's microhomology (4 bases, within h_R 5): without a microhomology no transcript but tP pairs it, so it
    is tP's splice read again, and one spliced placement stays."""
    r1s = [(16424, "96M1080N4M", 0, False), (16424, "100M", 0, True)]
    stats, _payload, rows = _scan(
        tmp_path, index, _template("credit_only", r1s, [(17612, "30M", 0, False)]), as_given=True
    )
    assert (stats.n_placed_unique, stats.n_placed_multimapping) == (1, 0)
    assert rows["splice_type"] == [SpliceType.SPLICED_ANNOT]


def test_two_proven_splices_to_two_acceptors_are_two_placements(index, tmp_path):
    """R1 runs 6 bases past gI's donor into either acceptor, past h_R 5 at both, and the 6 bases match both: two
    proven splices of two junctions, neither the other stopped short. Both stay."""
    r1s = [(2106, "94M200N6M", 0, False), (2106, "94M300N6M", 0, True)]
    stats = _scan(
        tmp_path, index, _template("acceptors", r1s, [(2520, "50M", 0, False)]), as_given=True
    )[0]
    assert (stats.n_placed_unique, stats.n_placed_multimapping) == (0, 1)


def test_a_reading_past_the_microhomology_is_another_placement(index, tmp_path):
    """R1 runs 5 bases into tA's exon 2, past h_R 4; the aligner also writes it contiguous, 5 bases into the intron,
    with one mismatch. The pair is one molecule as written, the intron's, so it is another placement, and both hits
    stay."""
    r1s = [(1205, "95M200N5M", 0, False), (1205, "100M", 1, True)]
    stats = _scan(
        tmp_path, index, _template("past", r1s, [(1600, "100M", 0, False)]), as_given=True
    )[0]
    assert (stats.n_placed_unique, stats.n_placed_multimapping) == (0, 1)


@pytest.mark.parametrize("order", [0, 1, 2, 3], ids=["ss", "su", "us", "uu"])
def test_the_contiguous_reading_of_two_mates_meeting_in_a_tandem_intron_stays(
    index, tmp_path, order
):
    """Both mates cross tH's 40-base intron by 20 bases, each within h 20, their readings meeting, and the aligner
    writes each mate twice, across and contiguous: four hits. The two that splice with one mate claim the splice
    through it and go. The two contiguous mates are one molecule as written, 200 bases over the whole intron, and base
    for base the same reads as the 160-base spliced molecule, each intron base a copy of the exon base across: a
    reading of its own (gDNA's, or a retained intron's), so it stays beside the splice for the EM to weigh."""
    r1s = [(14720, "80M40N20M", 0, False), (14720, "100M", 0, True)]
    r2s = [(14780, "20M40N80M", 0, False), (14820, "100M", 0, True)]
    if order & 1:
        r1s = r1s[::-1]
    if order & 2:
        r2s = r2s[::-1]
    stats, _payload, rows = _scan(tmp_path, index, _template("tandem4", r1s, r2s), as_given=True)
    assert (stats.n_placed_unique, stats.n_placed_multimapping) == (0, 1)
    assert rows["num_hits"] == [2, 2]
    assert set(rows["splice_type"]) == {SpliceType.SPLICED_ANNOT, SpliceType.UNSPLICED}


def test_the_aligners_contiguous_reading_is_kept_over_a_hit_read_unspliced_to_it(index, tmp_path):
    """tW: R1 crosses the 40-base intron 20 bases into exon 2 (within h_R 20) and is also written contiguous; R2 runs
    from 20 bases inside that intron (within h_L 20) across the next one by 4 bases (within h_R 4), and is also written
    stopped short. The hit of contiguous R1 and spliced R2 reads unspliced to the very blocks of the two contiguous
    mates, a hit the aligner wrote too: the aligner's own reading is kept, with its own records' NM (2 on the spliced
    R2, 0 on the stopped one). Three placements stay: both junctions, the first alone, and the contiguous molecule."""
    r1s = [(27120, "80M40N20M", 0, False), (27120, "100M", 0, True)]
    r2s = [(27220, "120M200N4M", 2, False), (27220, "124M", 0, True)]
    stats, _payload, rows = _scan(tmp_path, index, _template("ghost", r1s, r2s), as_given=True)
    assert (stats.n_placed_unique, stats.n_placed_multimapping) == (0, 1)
    assert rows["num_hits"] == [3, 3, 3]
    assert sorted(rows["nm"]) == [0, 0, 2]


@pytest.mark.parametrize("cigar", ["100M", "96M200N4M"], ids=["contiguous", "spliced"])
def test_one_read_beside_a_spliced_partner_counts_alike_however_it_is_written(
    index, tmp_path, cigar
):
    """R2 crosses tA's intron from 30 bases before it to 70 past it, which proves the splice. R1's last four bases are
    exon 2's, and the intron's first four too (h_R 4), so an aligner may write R1 on into the intron or across it: one
    spliced fragment either way, tA's alone, that trains the strand model."""
    records = _pair("spelt", 1204, cigar, 1270, r_cigar="30M200N70M", xs="+")
    stats, _payload, rows = _scan(tmp_path, index, records)
    assert (stats.n_placed_unique, stats.n_strand_trained) == (1, 1)
    assert rows["splice_type"] == [SpliceType.SPLICED_ANNOT]
    assert rows["t_indices"] == [_t(index, "tA")]


#: A spliced R1 (XS +) across a junction, the aligner's R1 stopped short of it, and R2 across it with no strand
#: tag: (R1's position, R2's position, the transcripts that hold the junction).
STRANDED_TWIN = {
    # tDa (+) and tDb (-) share the junction
    "both_strands": (26150, 26170, ("tDa", "tDb")),
    # tA (+) alone holds it
    "one_strand": (1250, 1270, ("tA",)),
}


@pytest.mark.parametrize("case", sorted(STRANDED_TWIN))
def test_a_twin_that_reads_the_intron_its_partner_skips_goes(index, tmp_path, case):
    """R1's spliced record carries XS +, so the splice is a plus-strand transcript's; its partner crosses the same
    junction untagged, and the twin of R2 with R1 stopped short claims the splice through it. That twin holds half of R1
    inside the junction that R2 skips, so no molecule has both, whichever transcripts hold the junction: the splice is
    the only placement and stays a plus-strand transcript's."""
    f_pos, r_pos, holders = STRANDED_TWIN[case]
    records = [
        record(case, R1_FWD, f_pos, "50M200N50M", r_pos, nh=2, nm=0, xs="+"),
        record(case, R1_FWD | SECONDARY, f_pos, "100M", r_pos, nh=2, nm=0),
        record(case, R2_REV, r_pos, "30M200N70M", f_pos, nh=2, nm=0),
    ]
    stats, _payload, rows = _scan(tmp_path, index, records, as_given=True)
    found = {index.t_df["t_id"].iloc[t] for t in rows["t_indices"]}
    assert (stats.n_placed_unique, stats.n_placed_multimapping) == (1, 0)
    assert found == set(holders[:1])


@pytest.mark.parametrize("partner_xs, holders", [(None, ("tDa", "tDb")), ("+", ("tDa",))])
def test_a_twin_goes_only_where_the_splice_has_its_transcripts(
    index, tmp_path, partner_xs, holders
):
    """R1 crosses the junction that tDa (+) and tDb (-) share by 4 bases, its record on +, and is also written stopped
    there, 4 bases into the intron (within h_R 4). R2 crosses the junction 50 bases each side. Where R2's record names no
    strand the splice is tDa's and the twin either's, so both placements stay and tDb loses no read. Where it is on +
    too the twin observes the splice's junction and goes."""
    records = [
        record("twin", R1_FWD, 26104, "96M200N4M", 26150, nh=2, nm=0, xs="+"),
        record("twin", R1_FWD | SECONDARY, 26104, "100M", 26150, nh=2, nm=0),
        record("twin", R2_REV, 26150, "50M200N50M", 26104, nh=2, nm=0, xs=partner_xs),
    ]
    stats, _payload, rows = _scan(tmp_path, index, records, as_given=True)
    found = {index.t_df["t_id"].iloc[t] for t in rows["t_indices"]}
    assert found == set(holders)
    several = len(holders) > 1
    assert (stats.n_placed_unique, stats.n_placed_multimapping) == (int(not several), int(several))


def test_a_proven_splice_keeps_out_its_twin_stopped_short_of_two_junctions(index, tmp_path):
    """R1 crosses tU's first intron into its 5-base exon and on across the 2,795-base second intron by 2 bases; the
    aligner also writes R1 stopped 4 bases into the first intron (within h_R 4), the rest clipped. R2 lies past the
    second intron, so only tU's splice holds the stopped reading to it: the twin stops short of both junctions at one
    end, and one spliced placement stays."""
    r1s = [(21107, "93M200N5M2795N2M", 0, False), (21107, "97M3S", 0, True)]
    stats, payload, rows = _scan(
        tmp_path, index, _template("micro", r1s, [(24250, "100M", 0, False)]), as_given=True
    )
    assert (stats.n_placed_unique, stats.n_placed_multimapping) == (1, 0)
    assert rows["splice_type"] == [SpliceType.SPLICED_ANNOT] and rows["num_hits"] == [1]
    assert int(payload.sj_count.sum()) == 2


#: Twins stopped short at their start, and at both ends: (R1's alignments, R2's), the spliced reading first.
STOPPED_SHORT_LEFT = {
    # tQ, tU's mirror: R2 starts 2 bases before tQ's 600-base intron and crosses its 5-base exon and the next intron;
    # its twin starts 4 bases inside that intron (within h_L 4), the rest clipped. R1 lies before the long intron.
    "two_junctions_at_its_start": (
        [(30050, "100M", 0, False)],
        [(30198, "2M600N5M200N93M", 0, False), (31001, "3S97M", 0, True)],
    ),
    # tZ: R1 crosses both introns by 10 bases each side of the 100-base exon; its twin runs 4 bases into each intron
    # from that exon (within h_L 4 and h_R 4), 6 bases clipped at each end. R2 lies past the 900-base intron.
    "one_junction_at_each_end": (
        [(31490, "10M200N100M900N10M", 0, False), (31696, "6S108M6S", 0, True)],
        [(32750, "100M", 0, False)],
    ),
}


@pytest.mark.parametrize("twin_first", [False, True], ids=["spliced_first", "twin_first"])
@pytest.mark.parametrize("case", sorted(STOPPED_SHORT_LEFT))
def test_a_proven_splice_keeps_out_its_twin_stopped_short_at_its_start(
    index, tmp_path, case, twin_first
):
    """The aligner's twin stops short of the splice at the mate's start as well as at its end: of tQ's two junctions
    at R2's start, or of tZ's first junction at R1's start and its second at R1's end. The twin as written is no
    molecule, and only the spliced transcript pairs it, through the microhomology: one spliced placement, both
    junctions tallied."""
    r1s, r2s = STOPPED_SHORT_LEFT[case]
    if twin_first:
        r1s, r2s = r1s[::-1], r2s[::-1]
    stats, payload, rows = _scan(tmp_path, index, _template(case, r1s, r2s), as_given=True)
    assert (stats.n_placed_unique, stats.n_placed_multimapping) == (1, 0)
    assert rows["splice_type"] == [SpliceType.SPLICED_ANNOT] and rows["num_hits"] == [1]
    assert int(payload.sj_count.sum()) == 2


#: R1 three ways, R2 once at [15440,15520). A: contiguous [15160,15240). B: across tM1's intron, 40 bases each side,
#: within h 50, so read unspliced as A's bases or as [15360,15440). C: across tM2's intron, 10 bases past it, within
#: h_R 10, read unspliced as [15360,15440).
CHAIN = {
    "A": (15160, "80M"),
    "B": (15160, "40M200N40M"),
    "C": (15360, "70M300N10M"),
}


@pytest.mark.parametrize("c_nm", [1, 0], ids=["c_worse", "c_tied"])
@pytest.mark.parametrize("order", ["ABC", "ACB", "BAC", "BCA", "CAB", "CBA"])
def test_a_dropped_hit_drops_nothing_else(index, tmp_path, order, c_nm):
    """B reads like A one way and like C the other, but A and C read nothing alike: two placements. A is the
    aligner's own reading and is kept, so B goes; C stays, whatever B shares with it and in whatever order the aligner
    wrote the three."""
    nm = {"A": 0, "B": 0, "C": c_nm}
    r1s = [(*CHAIN[x], nm[x], x != "A") for x in order]
    stats, _payload, rows = _scan(
        tmp_path, index, _template("chain", r1s, [(15440, "80M", 0, False)]), as_given=True
    )
    assert (stats.n_placed_unique, stats.n_placed_multimapping) == (0, 1)
    assert sorted(rows["genomic_start"]) == [15160, 15360]


@pytest.mark.parametrize("order", ["BC", "CB"])
def test_of_two_tied_readings_the_aligners_order_chooses_nothing(index, tmp_path, order):
    """B and C read alike and tie on every count: one is kept, the same one whichever the aligner wrote first."""
    r1s = [(*CHAIN[x], 0, True) for x in order]
    stats, _payload, rows = _scan(
        tmp_path, index, _template("tie", r1s, [(15440, "80M", 0, False)]), as_given=True
    )
    assert (stats.n_placed_unique, stats.n_placed_multimapping) == (1, 0)
    assert rows["genomic_start"] == [15160]


def test_the_unspliced_reading_alone_is_the_spliced_transcripts(index, tmp_path):
    """The same template written only contiguous, as an aligner that ties toward the unspliced reading does: tD's
    path pairs it, every base exonic, at tD's length."""
    rows = _scan(tmp_path, index, _pair("contiguous", 4204, "100M", 7150))[2]
    assert rows["splice_type"] == [SpliceType.SPLICED_IMPLICIT]
    t_d = rows["t_indices"].index(_t(index, "tD"))
    assert rows["exon_bp"][t_d] == 200 and rows["frag_lengths"][t_d] == 7250 - 4204 - 2700


@pytest.mark.parametrize("twin_first", [True, False], ids=["twin_first", "spliced_first"])
def test_the_aligners_reading_is_kept_whichever_way_the_hit_is_read(index, tmp_path, twin_first):
    """R1's two blocks are each within tH's microhomology on its side, so the mate reads unspliced two ways. The
    aligner's contiguous reading is the second of them: the two hits read alike, and the aligner's is kept."""
    spliced = _pair("both", 14785, "15M40N15M", 14900, nh=2, hi=1)
    twin = _pair("both", 14825, "30M", 14900, nh=2, hi=2, secondary=True)
    records = twin + spliced if twin_first else spliced + twin
    stats, _payload, rows = _scan(tmp_path, index, records, as_given=True)
    assert (stats.n_placed_unique, stats.n_placed_multimapping) == (1, 0)
    assert rows["genomic_start"] == [14825]


def test_which_mate_is_r1_does_not_choose_the_reading(index, tmp_path):
    """Both mates read unspliced two ways in tH's intron. The reading chosen is the same whether R1 is the forward
    mate or the reverse one."""
    rows = [
        _scan(
            tmp_path, index, _pair("order", 14790, "10M40N20M", 14780, "20M40N10M", r1_forward=r1f)
        )[2]
        for r1f in (True, False)
    ]
    assert rows[0]["splice_type"] != [SpliceType.SPLICED_ANNOT]
    assert rows[0]["genomic_start"] == rows[1]["genomic_start"]


#: Two hits read alike, the worse by one count (better R1, worse R1, the worse's NM): R1 runs 5 bases into either of
#: gI's acceptors, within h_R at both, so both are read unspliced to the same blocks. The worse alignment is the one
#: the alignments' own order would put first, so only the count keeps the better.
WORSE = {
    "mismatches": ("95M300N5M", "95M200N5M", 2),
    "clipped": ("95M200N5M", "2S93M2D300N5M", 0),
}


@pytest.mark.parametrize("worse_first", [True, False], ids=["worse_first", "better_first"])
@pytest.mark.parametrize("worse", sorted(WORSE))
def test_of_two_hits_read_alike_the_better_alignment_is_kept(index, tmp_path, worse, worse_first):
    """Two primaries, one with two mismatches or two clipped bases more: the other is kept, whichever the aligner
    wrote first."""
    better, cigar, nm = WORSE[worse]
    r1s = [(2105, better, 0, False), (2105, cigar, nm, False)]
    if worse_first:
        r1s = r1s[::-1]
    stats, _payload, rows = _scan(
        tmp_path, index, _template("alike", r1s, [(2520, "50M", 0, False)]), as_given=True
    )
    assert (stats.n_placed_unique, stats.n_placed_multimapping) == (1, 0)
    assert (rows["nm"], rows["clip"]) == ([0], [0])


@pytest.mark.parametrize("order", ["BC", "CB"])
def test_of_two_hits_read_alike_the_primary_is_kept(index, tmp_path, order):
    """B and C (above) read alike and tie but that C is the primary: C is kept, and its reading with it."""
    r1s = [(*CHAIN[x], 0, x == "B") for x in order]
    stats, _payload, rows = _scan(
        tmp_path, index, _template("primary", r1s, [(15440, "80M", 0, False)]), as_given=True
    )
    assert (stats.n_placed_unique, stats.n_placed_multimapping) == (1, 0)
    assert rows["genomic_start"] == [15360]


def test_a_mate_written_with_an_open_skip_reads_as_nothing_else(index, tmp_path):
    """Hit 1's R1 is within tK1's h_L and reads unspliced as [8297,8397). Hit 2's R1 opens on tK2's annotated skip
    and aligns [8297,8397): the same bases, but a mate whose CIGAR opens with an N is left as written. The template
    keeps both hits."""
    first = _pair("open", 8097, "3M200N97M", 8400, nh=2, hi=1)
    second = _pair("open", 7900, "397N100M", 8400, nh=2, hi=2, secondary=True)
    stats = _scan(tmp_path, index, first + second)[0]
    assert (stats.n_placed_unique, stats.n_placed_multimapping) == (0, 1)


# ── 5. The overhang price ───────────────────────────────────────────────────────────────────────────────────────


@pytest.mark.parametrize("m", [1, 4])
def test_both_readings_resolve_alike_and_the_bases_are_exonic(index, tmp_path, m):
    """A read running m <= h_R = 4 bases into tA's intron, written contiguous and written spliced: the same row (so
    the same candidates and likelihoods) and the same deposits, every base exonic on tA (no overhang to price), and
    tA's path, which cuts its intron from the mate gap, one of the fragment's hypotheses."""
    f_pos = 1300 - (100 - m)
    _, c_payload, contiguous = _scan(tmp_path, index, _pair("contiguous", f_pos, "100M", 1600))
    _, s_payload, spliced = _scan(
        tmp_path, index, _pair("spliced", f_pos, f"{100 - m}M200N{m}M", 1600)
    )
    assert spliced == contiguous and contiguous["splice_type"] == [SpliceType.SPLICED_IMPLICIT]
    assert _deposits(s_payload) == _deposits(c_payload)
    t_a = contiguous["t_indices"].index(_t(index, "tA"))
    assert contiguous["exon_bp"][t_a] == contiguous["read_length"][0] == 200
    assert contiguous["junction_mismatches"][t_a] == 0
    assert contiguous["frag_lengths"][t_a] == 1700 - f_pos - 200


def test_a_block_reaching_back_from_exon_2_is_credited_on_the_left(index, tmp_path):
    """R2 starts 3 bases before tA's second exon, within h_L: written contiguous or spliced, the same row and
    deposits, every base exonic on tA."""
    _, c_payload, contiguous = _scan(tmp_path, index, _pair("contiguous", 1150, "100M", 1497))
    _, s_payload, spliced = _scan(
        tmp_path, index, _pair("spliced", 1150, "100M", 1297, "3M200N97M")
    )
    assert spliced == contiguous and _deposits(s_payload) == _deposits(c_payload)
    t_a = contiguous["t_indices"].index(_t(index, "tA"))
    assert contiguous["exon_bp"][t_a] == 200 and contiguous["junction_mismatches"][t_a] == 0
    assert contiguous["frag_lengths"][t_a] == 1597 - 1150 - 200


@pytest.mark.parametrize(("m", "expected"), [(5, 1), (6, 1), (7, None), (8, None), (40, None)])
def test_past_the_microhomology_each_base_exon_2_does_not_share_is_a_mismatch(
    built, tmp_path, m, expected
):
    """R1 runs m bases into tA's intron, past h_R 4. Every base is tA's exon, read as exon 2's: base 5, which exon 2
    does not share, is one mismatch; base 6, which it shares by chance, costs nothing; the rest by the genome. At 40,
    the first 32 are read from the index and the 8 past them, beyond the microhomology, count."""
    genome, _, index = built
    rows = _scan(tmp_path, index, _pair("past", 1300 - (100 - m), "100M", 1600))[2]
    t_a = rows["t_indices"].index(_t(index, "tA"))
    assert rows["exon_bp"][t_a] == rows["read_length"][0] == 200
    found = rows["junction_mismatches"][t_a]
    assert found == _junction_mismatches(genome, 1300, 1500, m, "right")
    assert expected is None or found == expected


@pytest.mark.parametrize(
    ("t_id", "acceptor", "m", "expected"),
    [
        ("tA", 1500, 3, 0),
        ("tA", 1500, 4, 1),
        ("tA", 1500, 7, None),
        ("tC", 18400, 2, 0),
        ("tC", 18400, 3, 1),
    ],
)
def test_reaching_back_from_exon_2_each_base_exon_1_does_not_share_is_a_mismatch(
    built, tmp_path, t_id, acceptor, m, expected
):
    """R2 starts m bases before the second exon: tA's h_L is 3, tC's (minus strand, read on the genome) 2. Within h
    no base is a mismatch; one past it, one is; every base is the candidate's exon."""
    genome, _, index = built
    f_pos = acceptor - 350
    rows = _scan(
        tmp_path, index, _pair("back", f_pos, "100M", acceptor - m, xs="-" if t_id == "tC" else "+")
    )[2]
    t = rows["t_indices"].index(_t(index, t_id))
    assert rows["exon_bp"][t] == rows["read_length"][0] == 200
    found = rows["junction_mismatches"][t]
    assert found == _junction_mismatches(genome, acceptor - 200, acceptor, m, "left")
    assert expected is None or found == expected


def test_past_a_transcripts_end_the_bases_stay_its_overhang(index, tmp_path):
    """R2 runs 5 bases past tA's last base: no exon lies across, so the bases are tA's overhang, priced by
    ``overhang_alpha``, and no junction mismatch."""
    rows = _scan(tmp_path, index, _pair("end", 1550, "100M", 1705))[2]
    t_a = rows["t_indices"].index(_t(index, "tA"))
    assert rows["read_length"] == [200]
    assert rows["exon_bp"][t_a] == 195 and rows["junction_mismatches"][t_a] == 0


#: (transcript, its intron, the exon across's length): a block reaching m bases into the intron from exon 1.
SHORT_ACROSS = {
    "last_exon": ("tS", 20200, 20400, 10),
    "interior_exon": ("tU", 21200, 21400, 5),
}


@pytest.mark.parametrize("m_past", [0, 20], ids=["to_its_end", "past_its_end"])
@pytest.mark.parametrize("case", sorted(SHORT_ACROSS))
def test_past_a_short_exon_across_the_bases_stay_overhang(built, tmp_path, case, m_past):
    """For a transcript whose molecule splices the intron, a block's run into it reads the exon across, but only as
    far as that exon reaches: tS's last exon is 10 bases, past it tS's molecule ends; tU's second is 5, past it tU's
    molecule has spliced again. So of a run m bases in, the first ``min(m, across)`` are the transcript's exonic
    bases, each compared with the exon across, and the rest stay its overhang, however much of the genome past the
    exon the intron happens to share (tS's run is 30 bases, 20 of them past its end)."""
    genome, _, index = built
    t_id, s, e, across = SHORT_ACROSS[case]
    m = across + m_past
    rows = _scan(tmp_path, index, _pair("short", s + m - 100, "100M", s + m - 110))[2]
    t = rows["t_indices"].index(_t(index, t_id))
    assert rows["read_length"] == [110]
    assert rows["exon_bp"][t] == 110 - m_past
    assert rows["junction_mismatches"][t] == _junction_mismatches(genome, s, e, across, "right")


@pytest.mark.parametrize("m_past", [0, 20], ids=["to_its_end", "past_its_end"])
def test_reaching_back_past_a_short_exon_across_the_bases_stay_overhang(built, tmp_path, m_past):
    """The mirror, from exon 2: tL's second exon is 10 bases and the intron after it has h_L 30. R2 reaches m bases
    back into that intron from tL's third exon. Its first ``min(m, 10)`` bases are tL's exonic bases, each compared
    with the 10-base exon; past it tL's molecule has spliced again, and the rest stay its overhang."""
    genome, _, index = built
    s, e, across = 3130, 3330, 10
    m = across + m_past
    rows = _scan(tmp_path, index, _pair("short_left", e - m + 10, "100M", e - m))[2]
    t = rows["t_indices"].index(_t(index, "tL"))
    assert rows["read_length"] == [110]
    assert rows["exon_bp"][t] == 110 - m_past
    assert rows["junction_mismatches"][t] == _junction_mismatches(genome, s, e, across, "left")


def test_a_run_within_the_microhomology_but_past_the_exon_across_contradicts_its_transcript(
    built, tmp_path
):
    """tV's second exon is 10 bases and its first intron's run 30. R1 runs 30 bases into that intron, R2 lies in exon
    3. Within the run the bases are the intron's copy of the genome after the junction, but past the exon's 10 that is
    tV's next intron, not its molecule: the block proves nothing for tV within 10 bases only, so it contradicts tV,
    whose path joins no hypothesis and cuts only the second intron from the mate gap (the fragment's length on tV keeps
    the first), and its 20 bases past the exon are overhang."""
    genome, _, index = built
    rows = _scan(tmp_path, index, _pair("past_exon", 28130, "100M", 28650))[2]
    t_v = rows["t_indices"].index(_t(index, "tV"))
    assert rows["splice_type"] == [SpliceType.UNSPLICED]
    assert rows["frag_lengths"][t_v] == (28750 - 28130) - (28600 - 28410)
    assert rows["exon_bp"][t_v] == 70 + 10 + 100
    assert (
        rows["junction_mismatches"][t_v]
        == _junction_mismatches(genome, 28200, 28400, 10, "right")
        == 0
    )


def test_a_run_within_the_microhomology_but_back_past_the_exon_across_contradicts_its_transcript(
    built, tmp_path
):
    """tV's mirror: tL's second exon is 10 bases and the run back into the intron after it 30. R2 starts 30 bases
    inside that intron and runs into exon 3; R1 lies in exon 1. Past the exon's 10 bases the run is tL's first intron,
    not its molecule, so the block contradicts tL, whose path cuts only the first intron from the mate gap, and its 20
    bases past the exon are overhang."""
    genome, _, index = built
    rows = _scan(tmp_path, index, _pair("back_past_exon", 2750, "100M", 3300))[2]
    t_l = rows["t_indices"].index(_t(index, "tL"))
    assert rows["splice_type"] == [SpliceType.UNSPLICED]
    assert rows["frag_lengths"][t_l] == (3400 - 2750) - (3120 - 2920)
    assert rows["exon_bp"][t_l] == 100 + 10 + 70
    assert (
        rows["junction_mismatches"][t_l]
        == _junction_mismatches(genome, 3130, 3330, 10, "left")
        == 0
    )


def test_a_block_reading_a_whole_tandem_intron_shares_every_base(built, tmp_path):
    """tR's 40-base intron repeats into exon 2 for 50 bases. A block from exon 1 to the intron's last base reads, for
    tR, exon 2's first 40 bases, every one shared: the 8 past the index's 32 are read off the junction's own run,
    which outlasts the intron, so none is a mismatch."""
    genome, _, index = built
    rows = _scan(tmp_path, index, _pair("whole", 25140, "100M", 25130))[2]
    t_r = rows["t_indices"].index(_t(index, "tR"))
    assert rows["exon_bp"][t_r] == rows["read_length"][0] == 110
    assert rows["junction_mismatches"][t_r] == 0
    assert _junction_mismatches(genome, 25200, 25240, 40, "right") == 0


@pytest.mark.parametrize(
    ("side", "m", "expected"),
    [("right", 40, 0), ("right", 52, 2), ("left", 40, 0), ("left", 52, 2)],
)
def test_past_the_indexs_32_bases_the_junctions_run_still_shares_its_bases(
    built, tmp_path, side, m, expected
):
    """tM1's 200-base intron has h_L 50 and h_R 50. A block m bases in from either exon: past the index's 32 bases a
    base the run reaches is shared, so 40 bases in cost nothing, and at 52 the 2 past the run count."""
    genome, _, index = built
    if side == "right":
        records = _pair("long_run", 15200 - (100 - m), "100M", 15450)
    else:
        records = _pair("long_run", 15100, "100M", 15400 - m)
    rows = _scan(tmp_path, index, records)[2]
    t = rows["t_indices"].index(_t(index, "tM1"))
    assert rows["exon_bp"][t] == rows["read_length"][0] == 200
    assert rows["junction_mismatches"][t] == expected
    assert _junction_mismatches(genome, 15200, 15400, m, side) == expected


def test_a_block_spanning_an_intron_reads_no_exon_across(index, tmp_path):
    """R1 covers tB's whole 4-base intron: it reaches into the intron from neither side, so its 4 bases stay tB's
    overhang and are no mismatch."""
    rows = _scan(tmp_path, index, _pair("span", 16150, "100M", 16300))[2]
    t_b = rows["t_indices"].index(_t(index, "tB"))
    assert rows["exon_bp"][t_b] == 196 and rows["junction_mismatches"][t_b] == 0


def test_the_scan_hands_the_scorer_each_candidates_junction_mismatches(index, tmp_path):
    """The column reaches the scorer: R1 runs 5 bases into tA's intron, one base exon 2 does not share. Scored at two
    mismatch rates, tA's term moves by the difference of one mismatch's price; the nascent span, whose own bases they
    are, does not move."""
    terms = {}
    for eps in (0.002, 0.01):
        _stats, chunks = _scan_chunks(tmp_path, index, _pair("past", 1205, "100M", 1600))
        terms[eps] = _unit_terms(index, chunks, eps)
    t_a = _t(index, "tA")
    (span,) = [t for t in terms[0.002] if t != t_a]
    assert bool(index.t_df["is_synthetic"].iloc[span])
    price = {eps: sequence_log_penalties(eps)[0] for eps in (0.002, 0.01)}
    assert terms[0.01][t_a] - terms[0.002][t_a] == pytest.approx(
        price[0.01] - price[0.002], abs=1e-4
    )
    assert terms[0.01][span] == terms[0.002][span]


# ── 6. An expressed gene, and the pools ─────────────────────────────────────────────────────────────────────────


def _pipeline(tmp_path, index, records):
    bam = write_bam(tmp_path / "library.bam", records, REFS)
    config = PipelineConfig(
        em=EMConfig(seed=7, assignment_mode="fractional"), scan=BamScanConfig(total_threads=1)
    )
    pr = run_pipeline(bam, index, config)
    _stats, strand, buffer, payload = scan_and_buffer(bam, index, config.scan)
    with buffer:
        payload = drain_side_buffer(
            payload,
            index,
            strand,
            regions=RegionArrays.from_index(index),
            seed=config.second_pass_seed,
        )
    est, cal = pr.estimator, pr.calibration
    pools = pr.stats.n_intergenic + est.gdna_em_count + est.gdna_intergenic_em_count
    assert pools + est.t_counts.sum() == pytest.approx(pr.stats.n_fragments, abs=1e-6)
    np.testing.assert_allclose(
        cal.count_gdna_boundary + cal.count_rna_boundary,
        payload.boundary_unspliced_count.sum(1) + payload.boundary_spliced_count.sum(1),
        atol=1e-9,
    )
    return pr


def _artifacts(n, k=3):
    """``n`` pairs whose R1 runs k bases into tA's second exon, within h_R."""
    return [
        r
        for i in range(n)
        for r in _pair(f"artifact{i}", 1200 + k, f"{100 - k}M200N{k}M", 1600 + 5 * i)
    ]


def test_a_genomic_locus_is_not_certified_by_reads_within_the_microhomology(index, tmp_path):
    """gDNA tiles the reference, and five reads cross tA's junction within h_R. They are read unspliced: none is counted
    to tA, and calibration and the EM give RNA less than one of the 2,300 fragments there."""
    background = [
        r
        for k, pos in enumerate(range(100, GENOME - 300, 13))
        for r in _pair(f"gdna{k}", pos, "100M", pos + 150)
    ]
    pr = _pipeline(tmp_path, index, background + _artifacts(5))
    est, cal = pr.estimator, pr.calibration
    assert float(est.unambig_counts[_t(index, "tA")].sum()) == 0.0
    assert float(est.t_counts[_t(index, "tA")].sum()) == pytest.approx(0.0, abs=1e-3)
    assert float(np.asarray(cal.count_rna_sj).sum()) == 0.0
    assert float(np.asarray(cal.count_rna_boundary).sum()) == pytest.approx(0.0, abs=1.0)
    assert float(est.gdna_em_count) == pytest.approx(
        pr.stats.n_fragments - pr.stats.n_intergenic, abs=1.0
    )


def _run_into_intron(n, m, nm):
    """``n`` pairs whose R1 is written contiguous m bases into tA's intron, its NM ``nm``."""
    return [
        r for i in range(n) for r in _pair(f"run{i}", 1300 - (100 - m), "100M", 1600 + 5 * i, nm=nm)
    ]


#: Ten reads that run m bases into tA's intron, written contiguous, with their NM: four bases, all shared (h_R 4), and
#: five, the fifth of which exon 2 does not share, without a mismatch and with one.
RUNS = {"within_h": (4, 1), "past_h": (5, 0), "past_h_with_a_mismatch": (5, 1)}


@pytest.mark.parametrize("library", ["rna", "gdna"])
@pytest.mark.parametrize("run", sorted(RUNS))
def test_a_run_into_the_intron_is_priced_end_to_end_at_the_librarys_rate(
    index, tmp_path, library, run
):
    """In an RNA library (40 spliced tA pairs) every entered base within h_R is the exon across's, nothing is priced,
    and tA keeps the ten. One base past it the reads hold the intron's base, which tA spliced out, and what reads the
    bases whole, gDNA or the gene's unspliced span, takes them: priced, never gated. That holds with a mismatch in the
    reads too, which may lie anywhere. In a gDNA library (reads tiling the reference, a quarter with NM 1) they are
    gDNA's either way."""
    m, nm = RUNS[run]
    if library == "rna":
        records = [
            r
            for k in range(40)
            for r in _pair(f"rna{k}", 1280 - k, f"{20 + k}M200N{80 - k}M", 1580 + 2 * k)
        ]
    else:
        records = [
            r
            for k, pos in enumerate(range(100, GENOME - 300, 13))
            for r in _pair(f"gdna{k}", pos, "100M", pos + 150, nm=int(k % 4 == 0))
        ]
    pr = _pipeline(tmp_path, index, records + _run_into_intron(10, m, nm=nm))
    assert pr.stats.n_gated_out == 0
    t_a = float(pr.estimator.t_counts[_t(index, "tA")].sum())
    gdna = float(pr.estimator.gdna_em_count)
    whole = gdna + float(pr.estimator.synthetic_count)
    if library == "gdna":
        assert t_a == pytest.approx(0.0, abs=1e-3)
        assert gdna == pytest.approx(pr.stats.n_fragments - pr.stats.n_intergenic, abs=1.0)
    elif run != "within_h":
        assert t_a == pytest.approx(40.0, abs=0.5) and whole == pytest.approx(10.0, abs=0.5)
    else:
        assert t_a == pytest.approx(50.0, abs=0.5) and whole == pytest.approx(0.0, abs=0.5)


def test_an_expressed_gene_keeps_its_reads_within_the_microhomology(index, tmp_path):
    """tA expressed through 40 well-anchored spliced pairs and no gDNA: its ten reads 4 bases into exon 2 (within
    h_R) are read unspliced, so none is counted outright, yet they are still its RNA, every base exonic and
    nothing else at the locus to claim them."""
    spliced = [
        r
        for k in range(40)
        for r in _pair(f"rna{k}", 1280 - k, f"{20 + k}M200N{80 - k}M", 1580 + 2 * k)
    ]
    pr = _pipeline(tmp_path, index, spliced + _artifacts(10, k=4))
    assert pr.stats.n_fragments == 50
    assert float(pr.estimator.unambig_counts[_t(index, "tA")].sum()) == 40.0
    assert float(pr.estimator.t_counts[_t(index, "tA")].sum()) == pytest.approx(50.0, abs=0.5)
