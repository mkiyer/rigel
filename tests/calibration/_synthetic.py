"""Hand-built synthetic payloads for calibration unit tests.

A plain helper module (not ``conftest.py``) to avoid colliding with the top-level ``conftest`` that
several tests import by name.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from rigel.calibration.region_arrays import RegionArrays
from rigel.calibration.signature import BIT_EXON_NEG, BIT_EXON_POS
from rigel.calibration.substrate import PopulationView
from rigel.scan_payload import (
    N_FRAGMENT_POOLS,
    AccumulatorPayload,
    DeferredFragments,
    GapCensus,
    ScanQC,
)

#: A count is an integer, a fraction is float64. The accumulator deposits ``1/placements`` directly, so this fixture
#: builds the same number the accumulator would.


def make_synthetic_payload() -> tuple[AccumulatorPayload, RegionArrays]:
    """A 1-reference, 3-region payload with aligned :class:`RegionArrays`, every bank distinct.

    chr1 is cut at 0/100/200/300, so it owns 3 regions and 2 contiguous boundaries; the axes are off by one per
    reference, and one length for both would mask an axis mix-up. One sj boundary makes the third axis non-trivial.

    Regions: n0 +exon, n1 −exon, n2 intergenic. No two banks share a value, so a consumer reading the wrong one cannot
    pass by coincidence::

        region_contained_count   n0 [10, 2]   n1 [1, 20]   n2 [7, 8]
        boundary_unspliced_count   e0 [4, 1]    e1 [2, 3]
        boundary_spliced_count     e0 [0, 0]    e1 [6, 0]
        sj_count               j0 [9, 4]
    """
    n_regions, n_boundaries, n_sj = 3, 2, 1

    def bank(rows, values, dtype):
        return np.asarray(values, dtype=dtype).reshape(rows, 2)

    contained = bank(n_regions, [[10, 2], [1, 20], [7, 8]], np.uint32)
    unspliced = bank(n_boundaries, [[4, 1], [2, 3]], np.uint32)
    spliced = bank(n_boundaries, [[0, 0], [6, 0]], np.uint32)
    sj = bank(n_sj, [[9, 4]], np.uint32)

    def inv(counts, placements):
        """The float64 reciprocal sum that ``counts`` fragments at one placement count deposit. One column: the two
        strands are summed, because the length moments carry no strand axis.
        """
        return np.asarray(counts, np.float64).sum(axis=1) / placements

    def mass(counts, per_crossing=2):
        """The conserved mass a bank of ``counts`` crossings would deposit, at ``1/per_crossing`` each. One value per
        boundary (the strand columns summed, since the mass has no strand axis), and ``mass <= count`` holds because a
        crossing's share is at most one fragment. ``per_crossing = 2`` is the value for a fragment crossing two
        boundaries, as this fixture's geometry produces.
        """
        return np.asarray(counts, np.float64).sum(axis=1) / per_crossing

    payload = AccumulatorPayload(
        region_bounds=np.array([0, 100, 200, 300], dtype=np.int64),
        ref_region_bound_offsets=np.array([0, 4], dtype=np.int64),
        ref_region_offsets=np.array([0, n_regions], dtype=np.int64),
        ref_boundary_offsets=np.array([0, n_boundaries], dtype=np.int64),
        ref_sj_offsets=np.array([0, n_sj], dtype=np.int64),
        region_contained_count=contained,
        # per genome strand; every value differs from every other bank's so a consumer reading the wrong one cannot pass
        # by coincidence. In a real scan ΣS == deposited; this fixture's qc uses its own totals.
        region_start_count=np.array([[6, 5], [7, 5], [9, 4]], dtype=np.uint32),
        boundary_unspliced_count=unspliced,
        boundary_unspliced_inv_length_sum=inv(unspliced, 25),
        boundary_unspliced_mass=mass(unspliced),
        boundary_spliced_count=spliced,
        boundary_spliced_mass=mass(spliced),
        sj_count=sj,
        sj_inv_length_sum=inv(sj, 10),
        # Two columns summing to 1.3, the one-column total, so every expectation downstream of the substrate's fold is
        # the same.
        sj_mass=np.asarray(sj, np.float64) / 10.0,
        pool_lengths=np.zeros((N_FRAGMENT_POOLS, 201), dtype=np.int64),
        intergenic_fragments=np.zeros((0, 3), dtype=np.int32),
        deposited_lengths=np.zeros(201, dtype=np.uint32),
        # Nothing was deferred here, a real state: this fixture has no annotated intron in any mate gap. The empty
        # spellings live on the classes so a hand-built payload cannot get the `[0]`-not-`[]` offset wrong.
        deferred=DeferredFragments.empty(),
        gap_resolution=GapCensus.zeros(),
        qc=ScanQC(
            deposited=36,
            dropped_too_long=0,
            dropped_empty=0,
            dropped_strand_undefined=0,
            deferred_undetermined_gap=0,
            deferred_multiple_placements=0,
        ),
        max_length=200,
        n_refs=1,
        mismatches=0,
        aligned_bases=0,
    )
    region_df = pd.DataFrame(
        {
            "region_id": np.arange(3, dtype=np.int64),
            "ref_name": pd.array(["chr1"] * 3, dtype="string"),
            "start": np.array([0, 100, 200], dtype=np.int64),
            "end": np.array([100, 200, 300], dtype=np.int64),
            "length": np.array([100, 100, 100], dtype=np.int64),
            "signature": np.array([BIT_EXON_POS, BIT_EXON_NEG, 0], dtype=np.uint8),
        }
    )
    return payload, RegionArrays.from_frame(region_df, {"chr1": 0})


def make_synthetic_sj():
    """The :class:`SpliceJunctionGeometry` matching :func:`make_synthetic_payload`'s one sj boundary. ``calibrate``
    refuses a sj axis whose length differs from the payload's ``n_sj``, because an axis addressing another graph would
    place every splice on the wrong boundary. The sj runs ``region 0 → region 2``, splicing over region 1, so its donor
    and acceptor are different boundaries (0 and 1); a ``0 → 1`` sj would put both on one boundary and mask an endpoint
    mix-up.
    """
    from rigel.calibration.splice_graph import SpliceJunctionGeometry
    from rigel.types import Strand

    return SpliceJunctionGeometry(
        src_region=np.array([0], dtype=np.int64),
        dst_region=np.array([2], dtype=np.int64),
        strand=np.array([int(Strand.POS)], dtype=np.int8),
        reach_lo=np.array([100.0]),
        reach_hi=np.array([100.0]),
    )


def spike_pmf(mean: int = 50, max_size: int = 200) -> np.ndarray:
    """A fragment-length pmf with all its mass at ``mean``."""
    pmf = np.zeros(max_size + 1, dtype=np.float64)
    pmf[mean] = 1.0
    return pmf


def normal_pmf(mean=200.0, sd=50.0, lo=100, hi=300) -> np.ndarray:
    """A normal fragment-length pmf truncated to ``[lo, hi]``."""
    w = np.arange(hi + 1, dtype=np.float64)
    p = np.exp(-0.5 * ((w - mean) / sd) ** 2)
    p[(w < lo) | (w > hi)] = 0.0
    return p / p.sum()


def contained_support(lengths, pmf) -> np.ndarray:
    """The contained support ``Σ_{w ≥ 1} f(w)(ℓ − w + 1)⁺`` per piece of length ``ℓ``, by brute force over the pmf; 0
    for a piece shorter than every fragment. A zero-length molecule places nowhere."""
    w = np.arange(1, pmf.shape[0], dtype=np.float64)
    L = np.asarray(lengths, dtype=np.float64)[:, None]
    return (pmf[None, 1:] * np.maximum(L - w[None, :] + 1.0, 0.0)).sum(1)


def make_strand_models(p_r1_sense: float, n_observations: int, n_sj: int = 20):
    """A real :class:`StrandModels` with a chosen κ and observation count. The calibrator reads κ from the per-sj strand
    table, so a unit fixture supplies a real table. Observations are spread evenly over ``n_sj`` motif-POS sj, split
    sense/antisense to give exactly ``p_r1_sense``. Reads that all lie at one junction may be copies, and show no protocol.
    """
    from rigel.strand_model import SJStrandTable, StrandModel, StrandModels
    from rigel.types import Strand

    n_sj = min(n_sj, max(n_observations, 1))
    per = n_observations // n_sj
    rem = n_observations - per * n_sj
    depth = np.full(n_sj, per, dtype=np.int64)
    if n_sj:
        depth[0] += rem
    n_sense = np.rint(depth * float(p_r1_sense)).astype(np.int64)
    # Repair rounding so the marginal is exactly the requested rate where it can be.
    want = int(round(n_observations * float(p_r1_sense)))
    if n_sj and n_sense.sum() != want:
        n_sense[0] = np.clip(n_sense[0] + (want - n_sense.sum()), 0, depth[0])
    table = SJStrandTable(
        ref_id=np.zeros(n_sj, dtype=np.int32),
        start=np.arange(n_sj, dtype=np.int64) * 1000,
        end=np.arange(n_sj, dtype=np.int64) * 1000 + 100,
        motif_strand=np.full(n_sj, int(Strand.POS), dtype=np.int8),
        n_sense=n_sense,
        n_antisense=depth - n_sense,
    )
    return StrandModels(exonic_spliced=StrandModel.from_sj_table(table))


# ---------------------------------------------------------------------------
# The chain fixture: hand-built numbers on the region / boundary / sj axes.
# ---------------------------------------------------------------------------


def delta_pmf(length: int, size: int | None = None) -> np.ndarray:
    """A fragment-length pmf concentrated at one length, the simplest oracle for a divisor."""
    p = np.zeros((size or length) + 1, dtype=np.float64)
    p[length] = 1.0
    return p


def make_chain_parts(
    signatures,
    *,
    region_size_bp=1000.0,
    region_pos=0.0,
    region_neg=0.0,
    boundary_pos=0.0,
    boundary_neg=0.0,
    boundary_spliced=0.0,
    sj=None,
    gdna_fl=None,
    rna_fl=None,
    ref_names=None,
    boundary_flags=None,
):
    """A chain + substrate + geometry + statics over ``signatures``, on the region / boundary / sj axes. A reference
    with ``k`` regions owns ``k`` region rows and ``k − 1`` contiguous-boundary rows, with no terminal slots. Every
    per-object argument is broadcast, so a test states only the numbers it cares about.

    ``sj`` is a list of ``(src_region, dst_region, strand, reach_lo, reach_hi, count)``; each becomes a row on the sj
    axis and is placed on the boundaries it leaves and enters.

    Returns ``SimpleNamespace(chain, substrate, region_arrays, geometry, statics, sj)``.
    """
    from types import SimpleNamespace

    from rigel.calibration.region_chain import build_region_chain
    from rigel.calibration.region_geometry import build_region_geometry, build_region_statics
    from rigel.calibration.splice_graph import SpliceJunctionGeometry

    sig = np.asarray(signatures, dtype=np.uint8)
    n_regions = sig.shape[0]
    ref_names = list(ref_names or ["chr1"] * n_regions)
    ref_id = np.array(
        [{n: i for i, n in enumerate(dict.fromkeys(ref_names))}[r] for r in ref_names]
    )
    rno = np.zeros(int(ref_id.max()) + 2, dtype=np.int64)
    np.cumsum(np.bincount(ref_id, minlength=rno.shape[0] - 1), out=rno[1:])
    reo = np.zeros_like(rno)
    np.cumsum(np.maximum(np.diff(rno) - 1, 0), out=reo[1:])
    n_boundaries = int(reo[-1])

    def pair(pos, neg, n):
        return np.stack(
            [
                np.broadcast_to(np.asarray(pos, float), (n,)),
                np.broadcast_to(np.asarray(neg, float), (n,)),
            ],
            axis=1,
        ).copy()

    j = list(sj or [])
    sj_geometry = SpliceJunctionGeometry(
        src_region=np.array([x[0] for x in j], dtype=np.int64),
        dst_region=np.array([x[1] for x in j], dtype=np.int64),
        strand=np.array([x[2] for x in j], dtype=np.int8),
        reach_lo=np.array([float(x[3]) for x in j]),
        reach_hi=np.array([float(x[4]) for x in j]),
    )
    gdna_pmf = delta_pmf(200, 400) if gdna_fl is None else gdna_fl
    rna_pmf = delta_pmf(100, 400) if rna_fl is None else rna_fl
    region_sz = np.broadcast_to(np.asarray(region_size_bp, float), (n_regions,)).copy()

    region_counts = pair(region_pos, region_neg, n_regions)
    boundary_counts = pair(boundary_pos, boundary_neg, n_boundaries)
    # the populations as the substrate holds them (`substrate.PopulationView`), counts only: no reader here takes a mass
    substrate = SimpleNamespace(
        region_contained=PopulationView("region_contained", region_counts),
        boundary_unspliced=PopulationView("boundary_unspliced", boundary_counts),
        boundary_spliced=PopulationView(
            "boundary_spliced", pair(boundary_spliced, 0.0, n_boundaries)
        ),
        sj=PopulationView("sj", np.array([[float(x[5]), 0.0] for x in j]).reshape(len(j), 2)),
    )
    # a real frame, nothing masked: each reference's regions tile it from 0, so every reader of the observable genome
    # (the slot divisors among them) reads the partition itself
    if not np.array_equal(region_sz, np.round(region_sz)):
        raise ValueError("make_chain_parts: region sizes are whole bases")
    start = np.zeros(n_regions, dtype=np.int64)
    for r in range(rno.shape[0] - 1):
        sizes = region_sz[rno[r] : rno[r + 1]].astype(np.int64)
        start[rno[r] : rno[r + 1]] = np.concatenate([[0], np.cumsum(sizes)[:-1]])
    region_arrays = RegionArrays(
        ref_id=ref_id.astype(np.int32),
        start=start,
        end=start + region_sz.astype(np.int64),
        signature=sig,
        region_size_bp=region_sz,
        ref_offsets=rno.astype(np.int32),
        n_refs=int(rno.shape[0] - 1),
    )
    chain = build_region_chain(rno, reo)
    geometry = build_region_geometry(
        chain,
        substrate,
        region_arrays,
        sj_geometry,
        gdna_pmf,
        rna_pmf,
    )
    return SimpleNamespace(
        chain=chain,
        substrate=substrate,
        region_arrays=region_arrays,
        geometry=geometry,
        statics=build_region_statics(
            chain,
            region_arrays,
            np.zeros(n_boundaries, np.uint16) if boundary_flags is None else boundary_flags,
        ),
        sj=sj_geometry,
    )
