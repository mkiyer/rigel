"""A slot's own evidence on its composition, with no message, and the signature classification its chain slots carry.

One test per information source: the structural lock, the strands where the library's protocol preserves them, and
none. Each reads the solve's ``f_*`` and ``own_evidence``, whether the slot has evidence of its own. The last block
tests the ``free_*`` (RNA-crossing) masks ``build_region_statics`` carries onto the chain; that classification is
signature-only, so counts are irrelevant to it, and it is asserted across every region type and all four boundary types.
The strand decision itself is ``test_strand_balance.py``'s.
"""

from __future__ import annotations

from types import SimpleNamespace

import numpy as np

from rigel.calibration.diagnostics import SweepDiagnostics
from rigel.calibration.messages.silent import SilentPolicy
from rigel.calibration.region_chain import BOUNDARY, REGION, build_region_chain
from rigel.calibration.region_geometry import build_region_statics, g1_locked, init_beliefs
from rigel.calibration.signature import (
    BIT_EXON_NEG,
    BIT_EXON_POS,
    BIT_INTRON_POS,
)
from rigel.calibration.strand_balance import StrandBalance
from rigel.calibration.sweep import solve_chain

from _synthetic import make_chain_parts


# ── helpers ────────────────────────────────────────────────────────────────────────────────────────────────


def _delta_pmf(length):
    p = np.zeros(length + 1)
    p[length] = 1.0
    return p


def _scenario(kappa=0.9):
    """One ref, 3 regions: intergenic (pure gDNA) | exon+ (single-strand) | AMBIG. The chain is ``N E N E N`` (5 slots,
    regions at 0/2/4), and the two boundaries carry no counts, so this exercises the region axis alone.
    """
    parts = make_chain_parts(
        [0, BIT_EXON_POS, BIT_EXON_POS | BIT_EXON_NEG],
        region_size_bp=[1500.0, 900.0, 1200.0],
        # intergenic: symmetric gDNA; exon+: sense-tilted RNA (few antisense); AMBIG: symmetric.
        region_pos=[120.0, 200.0, 90.0],
        region_neg=[110.0, 9.0, 92.0],
        gdna_fl=_delta_pmf(200),
        rna_fl=_delta_pmf(100),
    )
    belief = init_beliefs(parts.statics)
    return parts.chain, parts.statics, parts.geometry, belief, parts.region_arrays


def _init(kappa=0.9):
    """The scenario solved with no message, the sweep under the silent policy."""
    chain, statics, geometry, belief, ra = _scenario(kappa)
    cap = SweepDiagnostics()
    out = solve_chain(
        chain,
        statics,
        geometry,
        belief,
        ra,
        strand=StrandBalance(kappa, 85, False),
        n_grid=60,
        logodds_window=10.0,
        policy=SilentPolicy(),
        diagnostics=cap,
    )
    return SimpleNamespace(
        f_g=np.asarray(out.f_g),
        f_pos=np.asarray(out.f_pos),
        f_neg=np.asarray(out.f_neg),
        own_evidence=np.asarray(cap.own_evidence),
    )


# ── the strands ────────────────────────────────────────────────────────────────────────────────────────────


def test_a_single_strand_slot_has_its_strands_as_evidence_where_they_are_informative():
    """A single-strand exon solves f_g from its strand split: it holds gDNA and sense RNA, and no antisense, because the
    − axis is structurally dead. On an unstranded library the same counts carry no information, and the slot has no
    evidence of its own."""
    ex = 2  # exon+ region slot
    ni = _init(kappa=0.95)
    assert ni.own_evidence[ex]
    assert 0.0 < ni.f_g[ex] < 1.0 and ni.f_pos[ex] > 0.0
    assert ni.f_neg[ex] == 0.0  # − strand dead
    assert not _init(kappa=0.5).own_evidence[ex]


def test_a_slot_with_no_read_has_no_evidence_of_its_own():
    """The scenario's boundaries hold no fragment. Their strand sets and the live channel are the exon's, and still they
    have no evidence of their own."""
    chain, *_ = _scenario()
    empty = np.asarray(chain.kind) == BOUNDARY
    assert empty.any() and not _init(kappa=0.95).own_evidence[empty].any()


def test_where_both_strands_admit_rna_the_split_is_no_evidence_of_the_share():
    """The strand split is one number. At an AMBIG region the RNA's own tilt is free, and any gDNA share fits the split
    with some tilt, so the slot's strands place the tilt alone and are no evidence of its gDNA."""
    ni = _init(kappa=0.9)
    assert not ni.own_evidence[4]  # AMBIG region slot, no intron row


# ── source 1: measured (structural pure gDNA) → composition certain ──────────────────────────────────────────


def test_measured_intergenic_is_structurally_certain():
    """An intergenic region is structurally pure gDNA: neither strand admissible (`g1_locked`) and the solve keeps its
    signature-binary ``f_g = 1``, the anchor the prior-free pass leans on, certain without any evidence of its own."""
    chain, statics, _geometry, _belief, _ra = _scenario(kappa=0.9)
    ni = _init(kappa=0.9)
    ig = 0  # intergenic region slot
    assert g1_locked(statics.free_pos, statics.free_neg)[ig]
    assert ni.f_g[ig] == 1.0 and ni.f_pos[ig] == 0.0 and ni.f_neg[ig] == 0.0


# ── no evidence ────────────────────────────────────────────────────────────────────────────────────────────


def test_an_ambiguous_slot_of_an_unstranded_library_has_no_evidence_of_its_own():
    """An AMBIG region on unstranded data has no signal of its own and no structural lock, and solves with no nan."""
    ni = _init(kappa=0.5)  # unstranded
    assert not ni.own_evidence[4]  # AMBIG region slot
    for arr in (ni.f_g, ni.f_pos, ni.f_neg):
        assert not np.any(np.isnan(arr))


def test_every_composition_lies_on_the_simplex():
    for kappa in (0.5, 0.9, 0.99):
        ni = _init(kappa=kappa)
        for arr in (ni.f_g, ni.f_pos, ni.f_neg):
            assert np.all(np.isfinite(arr)) and np.all(arr >= 0.0) and np.all(arr <= 1.0)


# ── the signature-only classification the chain carries: free_* ───────────────────────────────


def _build_statics(region_sigs):
    """Build a single-reference chain over ``region_sigs`` (genomic order) and return ``(chain, statics)``. ``k``
    regions own ``k − 1`` interior boundaries and there are no terminal slots, so a boundary always has a region on both
    sides and `build_region_statics` reads its flanks straight off the chain's adjacency.
    """
    sig = np.asarray(region_sigs, dtype=np.int64)
    n_reg = sig.shape[0]
    region_arrays = SimpleNamespace(
        signature=sig,
        region_size_bp=np.full(n_reg, 1000.0),
    )
    n_boundary = max(n_reg - 1, 0)
    chain = build_region_chain(np.array([0, n_reg]), np.array([0, n_boundary]))
    return chain, build_region_statics(chain, region_arrays, np.zeros(n_boundary, np.uint16))


def test_classifier_covers_region_and_boundary_types():
    # N0 exon+ | N1 exon+ | N2 intron+ | N3 intergenic | N4 ambig-exon | N5 ambig-exon
    # boundaries (5): E0(N0|N1) E1(N1|N2) E2(N2|N3) E3(N3|N4) E4(N4|N5), no terminals
    sigs = [
        BIT_EXON_POS,
        BIT_EXON_POS,
        BIT_INTRON_POS,
        0,
        BIT_EXON_POS | BIT_EXON_NEG,
        BIT_EXON_POS | BIT_EXON_NEG,
    ]
    chain, st = _build_statics(sigs)

    # masks are bool and full-length
    for m in (st.free_pos, st.free_neg):
        assert m.dtype == bool and m.shape[0] == st.n_slots

    kind, ref = np.asarray(chain.kind), np.asarray(chain.obj_idx)
    reg = np.where(kind == REGION)[0]  # N0..N5 (genomic order)
    bnd = np.where(kind == BOUNDARY)[0]  # E0..E4
    np.testing.assert_array_equal(ref[reg], np.arange(6))  # confirm genomic ordering
    np.testing.assert_array_equal(ref[bnd], np.arange(5))

    def state(i):
        return (bool(st.free_pos[i]), bool(st.free_neg[i]))

    # --- regions (free_pos, free_neg) ---
    assert state(reg[0]) == (True, False)  # exon+
    assert state(reg[2]) == (True, False)  # intron+
    assert state(reg[3]) == (False, False)  # intergenic: gDNA sink
    assert state(reg[4]) == (True, True)  # ambig-exon: both strands

    # --- boundaries: the four types. E0, N0|N1, is the first boundary.
    assert state(bnd[0]) == (True, False)  # exon↔exon+
    assert state(bnd[1]) == (True, False)  # exon↔intron+
    assert state(bnd[2]) == (False, False)  # intron↔intergenic: sink (no + crossing)
    assert state(bnd[3]) == (False, False)  # intergenic↔ambig-exon: sink
    assert state(bnd[4]) == (True, True)  # ambig↔ambig: AMBIG
