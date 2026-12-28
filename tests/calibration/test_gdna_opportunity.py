"""`rigel.calibration.gdna_opportunity`: the chance that a gDNA fragment lies wholly between genes, against a
brute-force enumerating oracle.

The oracle walks every start position on a small partition and applies the deposit rule's own criterion ("is this
fragment contained in exactly one region, and of which type?"), so the divisor is checked against the selection it
inverts rather than a re-derivation of itself. The rule is `tests/native/_accumulator_reference.py`'s ``FragmentPool``.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from _length_models import one_a_region
from rigel.calibration.gdna_opportunity import contained_opportunity, intergenic_probability
from rigel.calibration.region_arrays import RegionArrays
from rigel.calibration.signature import BIT_EXON_POS, BIT_INTRON_POS

TYPE_INTERGENIC, TYPE_INTRON, TYPE_EXON = 0, 1, 2


# ── the oracle ──────────────────────────────────────────────────────────────────────────────────


def enumerate_starts(
    region_bounds: list[int], types: list[int], width: int, mask: list[tuple[int, int]] = ()
) -> tuple[dict, int]:
    """Walk every start position on one reference: how many lie wholly in one region of each type, and how many there are.

    ``region_bounds`` is the reference's cut-point axis, ascending, first 0 and last ``L_ref``.
    ``types`` is one coarse type per region, so ``len(types) == len(region_bounds) - 1``. ``mask`` is
    the reference's unobservable runs, ``[start, end)``: a start whose fragment touches one is no start,
    for the regions and the total alike.
    """
    reference_length = region_bounds[-1]
    masked = np.zeros(reference_length, dtype=bool)
    for run_start, run_end in mask:
        masked[run_start:run_end] = True
    contained, total = {TYPE_INTERGENIC: 0, TYPE_INTRON: 0, TYPE_EXON: 0}, 0
    for start in range(0, reference_length - width + 1):
        end = start + width
        if masked[start:end].any():
            continue
        total += 1
        if not any(start < p < end for p in region_bounds[1:-1]):
            region = max(i for i, c in enumerate(region_bounds[:-1]) if c <= start)
            contained[types[region]] += 1
    return contained, total


def region_lengths_of(region_bounds: list[int]) -> np.ndarray:
    return np.diff(np.asarray(region_bounds, dtype=np.int64))


# ── the partitions the oracle is run over ───────────────────────────────────────────────────────

#: A 1 bp region (legal, and common in a real index), a region shorter than the widest fragment, adjacent same-type
#: regions, and both flank pairs present.
PARTITIONS = [
    ([0, 40, 41, 90, 200], [TYPE_INTERGENIC, TYPE_EXON, TYPE_INTRON, TYPE_EXON]),
    ([0, 10, 60, 61, 62, 130], [TYPE_INTRON, TYPE_EXON, TYPE_INTRON, TYPE_EXON, TYPE_INTERGENIC]),
    ([0, 100], [TYPE_INTERGENIC]),
    (
        [0, 5, 10, 15, 20, 25, 30],
        [TYPE_INTERGENIC, TYPE_EXON, TYPE_INTRON, TYPE_EXON, TYPE_INTRON, TYPE_EXON],
    ),
    ([0, 3, 250], [TYPE_EXON, TYPE_INTRON]),
]
WIDTHS = [1, 2, 3, 7, 20, 41, 55, 99, 130]

#: The partitions under an unobservable mask: a run inside a region, runs touching a boundary from its left,
#: from its right and across it, runs filling a region (a 1 bp one among them), two closer than a fragment, a
#: single base, and runs at a reference's two ends.
MASKED_PARTITIONS = [
    (*PARTITIONS[0], [(10, 12), (41, 42), (60, 63), (66, 70), (190, 200)]),
    (*PARTITIONS[1], [(5, 10), (60, 61), (100, 101)]),
    (*PARTITIONS[2], [(0, 3), (50, 51)]),
    (*PARTITIONS[3], [(9, 11), (20, 25)]),
    (*PARTITIONS[4], [(4, 6), (120, 125), (127, 130)]),
]

#: A coarse type's signature: one strand's bit types a region.
_SIGNATURE = {TYPE_INTERGENIC: 0, TYPE_INTRON: BIT_INTRON_POS, TYPE_EXON: BIT_EXON_POS}


def _masked_region_arrays(references) -> RegionArrays:
    """One reference per ``(region_bounds, types, mask)``; a reference with no bounds has no region."""
    regions, runs = [], []
    for i, (bounds, types, mask) in enumerate(references):
        regions += [
            (f"r{i}", s, e, _SIGNATURE[t]) for s, e, t in zip(bounds[:-1], bounds[1:], types)
        ]
        runs += [(f"r{i}", s, e) for s, e in mask]
    return RegionArrays.from_frame(
        pd.DataFrame(regions, columns=["ref_name", "start", "end", "signature"]),
        {f"r{i}": i for i in range(len(references))},
        pd.DataFrame(runs, columns=["ref", "start", "end"]),
    )


@pytest.mark.parametrize("region_bounds,types", PARTITIONS)
@pytest.mark.parametrize("width", WIDTHS)
def test_contained_opportunity_matches_enumeration(region_bounds, types, width):
    contained, total = enumerate_starts(region_bounds, types, width)
    lengths = region_lengths_of(region_bounds)
    for region_type in (TYPE_INTERGENIC, TYPE_INTRON, TYPE_EXON):
        selected = lengths[np.asarray(types) == region_type]
        assert contained_opportunity(selected, max(WIDTHS))[width] == contained[region_type]
    assert contained_opportunity(np.array([region_bounds[-1]]), max(WIDTHS))[width] == total


@pytest.mark.parametrize(
    "references",
    [[(*p, [])] for p in PARTITIONS]
    + [[p] for p in MASKED_PARTITIONS]
    + [[MASKED_PARTITIONS[0], ([], [], []), *MASKED_PARTITIONS[1:]]],
    ids=[f"whole{i}" for i in range(len(PARTITIONS))]
    + [f"masked{i}" for i in range(len(MASKED_PARTITIONS))]
    + ["several_references"],
)
def test_the_chance_is_the_oracles_over_the_observable_genome(references):
    """Over the observable genome a start whose fragment touches a masked base is no start: the chance is the oracle's
    count between genes over its count of all, exactly, and over several references (one with no region) their sums'."""
    got = intergenic_probability(_masked_region_arrays(references), max(WIDTHS))
    for width in WIDTHS:
        oracles = [enumerate_starts(b, t, width, mask) for b, t, mask in references if b]
        inside = sum(contained[TYPE_INTERGENIC] for contained, _ in oracles)
        total = sum(n for _, n in oracles)
        assert got[width] == (inside / total if total else 0.0), width


def test_a_longer_fragment_fits_between_genes_less_often():
    ra = _masked_region_arrays(
        [([0, 500, 700, 1900, 2000], [TYPE_INTERGENIC, TYPE_EXON, TYPE_INTERGENIC, TYPE_EXON], [])]
    )
    assert np.all(np.diff(intergenic_probability(ra, 400)[1:]) < 0)


def test_a_genome_without_a_stretch_between_genes_has_no_chance():
    ra = _masked_region_arrays([([0, 100, 300], [TYPE_EXON, TYPE_INTRON], [])])
    assert np.all(intergenic_probability(ra, 50) == 0.0)


def test_the_divisor_moves_a_laws_shape_and_no_evidence():
    """The 100 fragments between genes, each read by half, stand behind the law at any divisor, the divisor moves its shape,
    and RNA's law is untouched by it. The RNA pool spans several lengths on purpose: a law of one length is invariant
    under any divisor and could not show gDNA's leaking into it."""
    from types import SimpleNamespace

    from rigel.calibration.fl import build_fl_models

    pools = np.zeros((5, 21))
    pools[0, [5, 9, 14]] = 50.0, 30.0, 20.0
    pools[4, [8, 12, 17]] = 30.0, 25.0, 15.0
    payload = SimpleNamespace(
        pool_lengths=pools,
        intergenic_fragments=one_a_region(pools[0]),
        deposited_lengths=pools.sum(0),
        max_length=20,
    )
    crossing = np.linspace(0.0, 1.0, 21)
    flat, tilted = (
        build_fl_models(payload, sj_opportunity=crossing, gdna_opportunity=chance)
        for chance in (np.ones(21), np.linspace(1.0, 0.1, 21))
    )
    assert flat.n_gdna == tilted.n_gdna == 50.0
    assert tilted.gdna_pmf[14] > flat.gdna_pmf[14]
    np.testing.assert_array_equal(flat.rna_pmf, tilted.rna_pmf)


def test_the_chance_is_read_off_the_index_partition(mini_index):
    chance = intergenic_probability(RegionArrays.from_index(mini_index), 200)
    assert chance.shape == (201,)
    assert np.all((chance >= 0.0) & (chance <= 1.0)) and chance[1] > 0.0
