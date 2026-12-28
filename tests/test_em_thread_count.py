"""The EM gives one result whatever its thread count.

A locus whose E-step work reaches a thread's fair share runs on every thread: its E-step, its assignment's posteriors
and its repair's search. Each equivalence class's column sums go to a slot of their own and
are added in class order on every path, so the thread count changes only which thread runs a class. Sums reduced in
thread order would group differently at each thread count, and SQUAREM turns those ulps into whole isoforms; a draw
read out of unit order would put whole fragments elsewhere.
"""

from __future__ import annotations

import subprocess
import sys

import numpy as np
import pytest
from _em_harness import _UNSPLICED_SENSE, _make_locus_em_data
from rigel._em_impl.testing import OBJECTIVE_BLOCK, POSTERIOR_BLOCK_UNITS, ROWS_PER_TASK

from rigel.config import BamScanConfig, EMConfig, PipelineConfig
from rigel.estimator import AbundanceEstimator
from rigel.locus_partition import view_and_free
from rigel.pipeline import run_pipeline
from rigel.sim import GDNAConfig, ReadSimConfig, Scenario

SEED = 19

#: Thread counts at which a split of each class into row ranges per thread lands at a different row.
THREAD_COUNTS = (2, 3, 4, 16)


@pytest.fixture(scope="module")
def one_locus(tmp_path_factory):
    """One gene of three isoforms that share exons, under gDNA: one locus, so at any thread count above one it is
    the whole of the work and its E-step runs threaded, with classes deep enough that a split into row ranges per
    thread would land at a different row for every thread count."""
    work = tmp_path_factory.mktemp("em_threads")
    scenario = Scenario("em_threads", genome_length=9000, seed=SEED, work_dir=work / "sim")
    scenario.add_gene(
        "g1",
        "+",
        [
            {"t_id": "t1", "exons": [(1000, 1600), (2400, 3000), (4000, 4800)], "abundance": 100},
            {"t_id": "t2", "exons": [(1000, 1600), (4000, 4800)], "abundance": 70},
            {"t_id": "t3", "exons": [(1300, 1600), (2400, 3000), (4000, 4500)], "abundance": 40},
        ],
    )
    result = scenario.build_oracle(
        n_rna_fragments=40000,
        gdna_fraction=0.3,
        gdna_config=GDNAConfig(),
        sim_config=ReadSimConfig(
            frag_mean=220,
            frag_std=50,
            frag_min=80,
            frag_max=450,
            read_length=100,
            strand_specificity=0.99,
            seed=SEED,
        ),
    )
    yield result
    scenario.cleanup()


def _solve(one_locus, threads: int):
    config = PipelineConfig(
        em=EMConfig(n_threads=threads, assignment_mode="fractional"),
        scan=BamScanConfig(sj_strand_tag="auto", total_threads=1),
        emit_locus_stats=True,
    )
    return run_pipeline(one_locus.bam_path, one_locus.index, config=config).estimator


@pytest.fixture(scope="module")
def single_thread(one_locus):
    return _solve(one_locus, 1)


@pytest.mark.parametrize("threads", THREAD_COUNTS)
def test_the_em_result_is_the_same_at_every_thread_count(one_locus, single_thread, threads):
    threaded = _solve(one_locus, threads)
    assert [s["estep_threads_used"] for s in threaded.locus_stats] == [threads], (
        "the locus must run its E-step on every thread, or this gate holds nothing"
    )
    reference = np.asarray(single_thread.t_counts)
    result = np.asarray(threaded.t_counts)
    moved = np.abs(result - reference).max()
    assert np.array_equal(result, reference), (
        f"{threads} EM threads moved a transcript count by {moved!r} against one thread"
    )
    assert threaded.gdna_em_count == single_thread.gdna_em_count


# ---------------------------------------------------------------------------------------------------------------------
# The assignment at every thread count: a mega-locus computes its units' posteriors a block at a time and searches its
# repair's layers on every thread, and each must leave every count, every winner and every posterior sum where one
# thread leaves it.
# ---------------------------------------------------------------------------------------------------------------------


def _mosaic(n_units, n_t, seed):
    """Units over random subsets of up to six of `n_t` transcripts, with log-likelihoods on a 0.1 grid, so units share
    rows and classes hold more than one unit a row."""
    rng = np.random.default_rng(seed)
    units, liks = [], []
    for _ in range(n_units):
        k = int(rng.integers(1, 7))
        units.append(sorted(rng.choice(n_t, size=k, replace=False).tolist()))
        liks.append(rng.normal(0.0, 1.0, size=k).round(1).tolist())
    return units, liks


_BLOCK_MOSAIC = _mosaic(POSTERIOR_BLOCK_UNITS + 5000, 40, seed=7)

#: The draw strands units here (the shared candidates come first), so the repair runs; rounding no assignment reaches
#: makes it run its fallback; and the mosaic holds more units than one block of posteriors.
ASSIGNMENT_FIXTURES = {
    "ordered_against_the_draw": {
        "units": [[0, 1]] * 2000 + [[1, 2]] * 40 + [[0, 2]] * 7,
        "unambig": ((0, 995.0), (1, 5.0)),
        "n_t": 3,
    },
    "unreachable": {
        "units": [[0, 1], [2, 3, 4, 5], [2], [2, 7, 8], [5], [4, 6]],
        "unambig": ((7, 1.0), (8, 1.0), (9, 1.0), (10, 2.0)),
        "n_t": 11,
    },
    "past_one_block": {
        "units": _BLOCK_MOSAIC[0],
        "log_liks": _BLOCK_MOSAIC[1],
        "n_t": 40,
        "include_gdna": True,
        "unambig": ((0, 50.0),),
    },
}


def _assign(fixture, *, threads, mode, seed):
    kw = ASSIGNMENT_FIXTURES[fixture]
    rc = AbundanceEstimator(
        kw["n_t"],
        em_config=EMConfig(seed=seed, assignment_mode=mode, n_threads=threads, iterations=200),
    )
    for t, n in kw["unambig"]:
        rc.unambig_counts[t, _UNSPLICED_SENSE] = n
    em_data, loci, gdna_prior = _make_locus_em_data(
        kw["units"],
        log_liks_per_unit=kw.get("log_liks"),
        num_transcripts=kw["n_t"],
        rc=rc,
        include_gdna=kw.get("include_gdna", False),
    )
    part = view_and_free(em_data, loci)[0]
    out = rc.run_batch_locus_em_partitioned(
        [part],
        [loci[0].transcript_indices],
        gdna_prior,
        emit_locus_stats=True,
        emit_assignments=True,
    )
    arrays = {
        "counts": rc.em_counts.copy(),
        "gdna": np.float64(out[0]),
        "winners": np.asarray(out[3]),
        "winner_posteriors": np.asarray(out[4]),
        "posterior_sq_sum": rc._em_posterior_sq_sum.copy(),
        "posterior_mass": rc._em_posterior_mass.copy(),
    }
    return arrays, rc.locus_stats[0]


@pytest.mark.parametrize("fixture", sorted(ASSIGNMENT_FIXTURES))
@pytest.mark.parametrize("mode", ("sample", "fractional"))
def test_the_assignment_is_the_same_at_every_thread_count(fixture, mode):
    stranded = unrepaired = 0
    for seed in range(4 if mode == "sample" else 1):
        reference, stats = _assign(fixture, threads=1, mode=mode, seed=seed)
        stranded += stats["assignment_stranded"]
        unrepaired += stats["assignment_unrepaired"]
        for threads in (2, 3, 8):
            result, threaded = _assign(fixture, threads=threads, mode=mode, seed=seed)
            assert threaded["estep_threads_used"] == threads, (
                "the locus must run on every thread, or this holds nothing"
            )
            assert (threaded["assignment_stranded"], threaded["assignment_unrepaired"]) == (
                stats["assignment_stranded"],
                stats["assignment_unrepaired"],
            )
            for name, want in reference.items():
                assert np.array_equal(result[name], want), (
                    f"{fixture}, {mode}, seed {seed}: {threads} threads moved {name}"
                )
    if mode == "sample" and fixture == "ordered_against_the_draw":
        assert stranded > 0, "the draw stranded nothing, so the repair was never exercised"
    if mode == "sample" and fixture == "unreachable":
        assert unrepaired > 0, (
            "the exact targets were reachable, so the repair's fallback was never exercised"
        )
    if fixture == "past_one_block":
        assert len(ASSIGNMENT_FIXTURES[fixture]["units"]) > POSTERIOR_BLOCK_UNITS


@pytest.mark.parametrize("mode", ["vbem", "map"])
def test_a_deep_locus_of_thousands_of_transcripts_is_the_same_at_every_thread_count(mode):
    """A locus of a repeat family's transcripts, under an RNA prior that weighs its components' split less than their
    total: the threads share the objective's own sum over the components, and each group's part of every count. The
    prior is heavy enough that a wrong sum rejects steps the right one takes, and the counts end elsewhere."""
    n_t, n_units = 3 * OBJECTIVE_BLOCK, ROWS_PER_TASK + 4000
    units, liks = _mosaic(n_units, n_t, seed=11)
    group = (np.arange(n_units) % 3 == 0).astype(np.uint8)

    def solve(threads):
        config = EMConfig(
            mode=mode, assignment_mode="fractional", n_threads=threads, iterations=400
        )
        est = AbundanceEstimator(n_t, em_config=config)
        data, loci, gdna_prior = _make_locus_em_data(
            units, log_liks_per_unit=liks, num_transcripts=n_t, rc=est, include_gdna=True
        )
        *_, mass, by_group = est.run_batch_locus_em_partitioned(
            [view_and_free(data, loci)[0]],
            [loci[0].transcript_indices],
            gdna_prior,
            rna_prior_count=np.array([2000.0]),
            emit_locus_stats=True,
            emit_class_mass=True,
            unit_group=group,
        )
        assert est.locus_stats[0]["estep_threads_used"] == threads
        return est.em_counts.copy(), mass, by_group

    counts, mass, by_group = solve(1)
    assert by_group[:, 0].sum() > by_group[:, 1].sum() > 0
    np.testing.assert_allclose(by_group.sum(axis=1), counts.sum(axis=1), rtol=1e-12)
    for threads in (2, 5):
        got = solve(threads)
        np.testing.assert_array_equal(got[0], counts, err_msg="counts")
        np.testing.assert_array_equal(got[1], mass, err_msg="class masses")
        np.testing.assert_array_equal(got[2], by_group, err_msg="counts by group")


@pytest.mark.parametrize("failing_worker", [0, 1, 3])
def test_a_worker_out_of_memory_reaches_the_caller(failing_worker):
    """A worker that fails between two phases must not leave the others waiting at the barrier, nor let any of them read
    in the second what it left unbuilt. Run in a child process, so a hang is a failure here and not a stuck suite."""
    script = (
        "import numpy as np\n"
        "from rigel._em_impl.testing import two_phases\n"
        "ran = np.zeros(4, np.int32)\n"
        "two_phases(-1, ran)\n"
        "assert ran.tolist() == [1, 1, 1, 1]\n"
        "ran[:] = 0\n"
        "try:\n"
        f"    two_phases({failing_worker}, ran)\n"
        "finally:\n"
        "    assert not ran.any()\n"
    )
    child = subprocess.run(
        [sys.executable, "-c", script], capture_output=True, text=True, timeout=30
    )
    assert child.returncode == 1, child.stderr
    assert "MemoryError" in child.stderr, child.stderr
    assert "AssertionError" not in child.stderr, child.stderr  # raised beside it, and masked by it
