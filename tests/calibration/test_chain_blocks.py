"""The chain is solved a block at a time, and only for the slots that are requested. Neither moves a result: each block
reads its own slots' splice evidence and their own gDNA law, and a message is the same whoever reads it."""

from __future__ import annotations

import numpy as np
import pytest
from _synthetic import delta_pmf, make_chain_parts, make_strand_models

from rigel.calibration.landscape import DensityLandscape
from rigel.calibration.messages.silent import SilentPolicy
from rigel.calibration.messages.transfer import TransferPolicy
from rigel.calibration.region_geometry import init_beliefs
from rigel.calibration.signature import BIT_EXON_POS, BIT_INTRON_POS
from rigel.calibration.splice_evidence import splice_evidence
from rigel.calibration.strand_balance import fit_strand_balance
from rigel.calibration.sweep import solve_chain
from rigel.types import Strand

POS = int(Strand.POS)


SOLUTION = ("f_g", "f_pos", "f_neg", "var_gdna", "error_gdna", "has_composition")
BOTH = pytest.mark.parametrize(
    "policy", [SilentPolicy(), TransferPolicy(kappa=0.5)], ids=["silent", "transfer"]
)


def _genes(policy):
    """Sixty genes of one exon to four, whole or cut in two, in a library without strands. The splices of each leave its
    RNA a room of their own, and the exons are read by another law than the rest. Returns the slots that a sweep solves,
    those that admit RNA and hold a fragment, and a function that sweeps the chain in blocks of so many slots for the
    requested slots."""
    rng = np.random.default_rng(4)
    signature, junctions = [0], []
    for _ in range(60):
        for i in range(int(rng.integers(1, 5))):
            if i:
                junctions.append(
                    (
                        len(signature) - 1,
                        len(signature) + 1,
                        POS,
                        500.0,
                        500.0,
                        float(rng.integers(0, 60)),
                    )
                )
                signature.append(BIT_INTRON_POS)
            signature += [BIT_EXON_POS] * int(rng.integers(1, 3))
        signature.append(0)
    signature = np.array(signature)
    exon = signature == BIT_EXON_POS
    parts = make_chain_parts(
        signature, sj=junctions, region_size_bp=np.where(exon, 400.0, 2000.0),
        region_pos=rng.poisson(np.where(exon, 60.0, 4.0)).astype(float), region_neg=rng.poisson(np.where(exon, 60.0, 4.0)).astype(float),
        boundary_pos=rng.poisson(3.0, signature.size - 1).astype(float),
    )  # fmt: skip
    evidence = splice_evidence(
        parts.chain, parts.statics, parts.geometry, parts.region_arrays, parts.sj,
        parts.substrate.sj.total_count, delta_pmf(100, 400),
    )  # fmt: skip
    rate = np.linspace(-9.0, 0.0, 50)
    low, high = (-0.5 * (rate - at) ** 2 for at in (-6.0, -2.0))
    prior = DensityLandscape(log_rho=rate, logP=low, weight=1.0, logP_free=low, exons=high)

    def solved(block_slots=None, requested=None):
        return solve_chain(
            parts.chain, parts.statics, parts.geometry, init_beliefs(parts.statics), parts.region_arrays,
            strand=fit_strand_balance(make_strand_models(0.5, 0)), n_grid=101, logodds_window=10.0, gdna_prior=prior,
            splices=evidence, policy=policy, block_slots=block_slots, requested=requested,
        )  # fmt: skip

    admits = np.asarray(parts.statics.free_pos) | np.asarray(parts.statics.free_neg)
    return admits & (np.asarray(parts.geometry.unspliced_count).sum(axis=1) > 0.0), solved


@BOTH
def test_how_the_chain_is_cut_moves_no_slot(policy):
    """Solved whole, a few genes at a time or each by itself, with messages or without any, every slot has the same
    solution to the bit."""
    _, solved = _genes(policy)
    whole = solved()
    for block_slots in (1, 40):
        cut = solved(block_slots)
        for name in SOLUTION:
            np.testing.assert_array_equal(getattr(cut, name), getattr(whole, name), err_msg=name)


@BOTH
@pytest.mark.parametrize("share", [0.02, 0.5])
def test_no_solution_depends_on_which_others_are_requested(policy, share):
    """A few slots alone, or half of them: each that can be solved has the solution of the whole chain, to the bit, though
    the messages it reads were made for it. One that is not requested keeps the belief that the sweep was handed."""
    solvable, solved = _genes(policy)
    whole, none = solved(), solved(requested=np.zeros(solvable.size, bool))
    for seed in range(4):
        requested = np.random.default_rng(seed).random(solvable.size) < share
        some, on = solved(requested=requested), requested & solvable
        assert on.sum() > 1 and np.sum(~requested & solvable) > 20
        for name in SOLUTION:
            np.testing.assert_array_equal(
                getattr(some, name)[on], getattr(whole, name)[on], err_msg=name
            )
        for name in SOLUTION[:-1]:
            np.testing.assert_array_equal(
                getattr(some, name)[~on], getattr(none, name)[~on], err_msg=name
            )
    assert np.any(np.asarray(whole.f_g)[solvable] != np.asarray(none.f_g)[solvable])
