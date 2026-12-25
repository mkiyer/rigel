"""The calibration's tilt cache (``native/tilt_cache.h``): a λ row's tilt integral kept by one sweep and read back by a
later one is the integral it replaces, to the bit.

A row's integral reads the slot's counts, κ, the lattice and the slot's delivered RNA level row, and none of what the
refits change (the gDNA arm, the composition and intron rows, the no-RNA atom) or of the incoming belief. The cache keeps
each slot's inputs and reads a row back only where they are the kept ones bit for bit. One gate moves a single slot's
inputs one at a time. The others run one captured sweep through the shipped policy with and without a cache, and the last
runs the whole calibration both ways.

The substrate is the prior toy's contaminated library with one antisense gene laid over the first gene's exons, so that
slots admit both strands and receive delivered rows: only there does the final solve integrate a tilt row. The shared
toy (``_prior_toy``) has none.
"""

from __future__ import annotations

import sys
from dataclasses import fields, replace

import numpy as np
import pytest
from _psi_reference import cube_rows_of, psi_solve

from rigel.calibration import sweep as SW
from rigel.native import TiltCache
from rigel.sim import GDNAConfig, ReadSimConfig, Scenario


def _six(belief):
    return {
        f: np.asarray(getattr(belief, f))
        for f in ("f_g", "f_pos", "f_neg", "var_gdna", "error_gdna", "has_composition")
    }


@pytest.fixture(scope="module")
def antisense(tmp_path_factory):
    """The antisense toy's first sweep, captured from a calibrate run as ``_transfer_harness.capture_sweep_inputs``
    captures the shared toy's (``args`` and ``kw``), and ``calibrate``'s own keyword arguments."""
    from rigel.calibration.region_arrays import RegionArrays
    from rigel.calibration.splice_graph import build_boundary_flags_array, build_sj_geometry_arrays
    from rigel.config import CalibrationConfig, PipelineConfig
    from rigel.pipeline import library_fl_models, scan_and_buffer

    sc = Scenario(
        "as", genome_length=9000, seed=17, work_dir=tmp_path_factory.mktemp("antisense_sim")
    )
    sc.add_gene(
        "g1",
        "+",
        [
            {"t_id": "t1", "exons": [(600, 1100), (1800, 2300)], "abundance": 60},
            {"t_id": "t1b", "exons": [(1000, 1100), (1800, 1900)], "abundance": 30},
        ],
    )
    sc.add_gene("g2", "-", [{"t_id": "t2", "exons": [(900, 1500), (2100, 2900)], "abundance": 40}])
    sc.add_gene("g3", "+", [{"t_id": "t3", "exons": [(6600, 7100), (7800, 8300)], "abundance": 25}])
    toy = sc.build_oracle(
        n_rna_fragments=4000,
        gdna_fraction=1.0,
        nascent_abundance=15.0,
        sim_config=ReadSimConfig(
            frag_mean=180,
            frag_std=30,
            frag_min=80,
            frag_max=400,
            read_length=90,
            strand_specificity=0.99,
            seed=17,
        ),
        gdna_config=GDNAConfig(abundance=0.0, frag_mean=240, frag_std=45),
    )
    index = toy.index
    _stats, strand_model, _buf, payload = scan_and_buffer(
        str(toy.bam_path), index, PipelineConfig().scan
    )
    ra = RegionArrays.from_index(index)
    fl = library_fl_models(payload, index, ra)
    calibrate_kw = dict(
        payload=payload,
        config=CalibrationConfig(),
        region_arrays=ra,
        strand_model=strand_model,
        gdna_fl_pmf=fl.gdna_pmf,
        rna_fl_pmf=fl.rna_pmf,
        sj=build_sj_geometry_arrays(index),
        boundary_flags=build_boundary_flags_array(index),
    )
    calibrate_mod = sys.modules["rigel.calibration.calibrate"]
    grabbed: list = []
    orig = SW.solve_chain

    def spy(*args, **kw):
        if not grabbed:
            grabbed.append((args, dict(kw)))
        return orig(*args, **kw)

    calibrate_mod.solve_chain = spy
    try:
        calibrate_mod.calibrate(**calibrate_kw)
    finally:
        calibrate_mod.solve_chain = orig
    args, kw = grabbed[0]
    kw = {k: v for k, v in kw.items() if k not in ("policy", "diagnostics", "tilt_cache")}
    return dict(args=args, kw=kw, calibrate_kw=calibrate_kw)


def _run(si, *, args=None, **over):
    """One sweep of the captured inputs."""
    from rigel.calibration.messages.transfer import TransferPolicy

    kw = dict(si["kw"])
    kw.update(over)
    policy = TransferPolicy(kappa=float(si["kw"]["strand"].rna_sense_frac))
    return _six(SW.solve_chain(*(args or si["args"]), **kw, policy=policy))


def _same(got, want, what):
    for f in want:
        assert np.array_equal(got[f], want[f], equal_nan=True), f"{what}: {f} differs"


def test_a_row_read_back_is_the_integral_it_replaces(antisense):
    """A first sweep with an empty cache integrates and keeps every row it solves; a second sweep on the same inputs reads
    every one of them back and integrates none; both beliefs are the uncached sweep's to the bit."""
    plain = _run(antisense)
    cache = TiltCache()
    first = _run(antisense, tilt_cache=cache)
    kept = cache.rows_computed
    assert kept > 0 and cache.rows_reused == 0, "the substrate integrates no tilt row"
    second = _run(antisense, tilt_cache=cache)
    assert (cache.rows_reused, cache.rows_computed) == (kept, 0)
    _same(first, plain, "the keeping sweep")
    _same(second, plain, "the reading sweep")


def test_what_the_refits_change_does_not_touch_the_kept_rows(antisense):
    """The no-RNA atom joins a row after its integral, as the gDNA arm does, so a sweep that adds it reads the kept rows
    back and still gives the uncached sweep's belief with the atom."""
    n = int(antisense["args"][0].n_slots)
    atom = np.zeros(n)
    plain = _run(antisense, atom=atom)
    cache = TiltCache()
    _run(antisense, tilt_cache=cache)
    kept = cache.rows_computed
    got = _run(antisense, tilt_cache=cache, atom=atom)
    assert cache.rows_reused == kept and cache.rows_computed == 0
    _same(got, plain, "with the atom")


def test_a_moved_belief_reads_its_rows_back(antisense):
    """A row's integral reads nothing of the incoming belief, so a sweep from a moved belief reads every kept row back
    and integrates none; its belief is the uncached sweep's from that belief."""
    chain, statics, geometry, belief, region_arrays = antisense["args"]
    moved = replace(belief, f_g=np.clip(np.asarray(belief.f_g) * 0.9 + 0.05, 0.0, 1.0))
    args = (chain, statics, geometry, moved, region_arrays)
    plain = _run(antisense, args=args)
    cache = TiltCache()
    _run(antisense, tilt_cache=cache)
    kept = cache.rows_computed
    got = _run(antisense, args=args, tilt_cache=cache)
    assert (cache.rows_reused, cache.rows_computed) == (kept, 0)
    _same(got, plain, "from the moved belief")


#: One slot of both strands with a level delivered on each, as the single-slot solve takes it.
_SLOT = dict(
    plus=400.0, minus=150.0, kappa=0.95, pos=0.5, neg=-0.5, total=550.0, opportunity=300.0, rho_ref=0.5
)  # fmt: skip


def _one_slot(tilt_cache=None, **moved):
    """The slot's solution. ``pos`` and ``neg`` are where each strand's lower limit begins to bite."""
    s = _SLOT | moved
    u = np.linspace(-6.0, 6.0, 121)
    pos, neg = (-30.0 * np.minimum(u - s[strand], 0.0) ** 2 for strand in ("pos", "neg"))
    rows = cube_rows_of({0: (pos, neg, s["total"], s["opportunity"], s["rho_ref"])}, u)
    kw = dict(kappa=s["kappa"], n_grid=u.size, L=6.0, cube_rows=rows, tilt_cache=tilt_cache)
    return np.array(psi_solve([s["plus"]], [s["minus"]], [True], [True], **kw))


@pytest.mark.parametrize("name", _SLOT)
def test_a_slot_whose_input_moves_integrates_again(name):
    """A row is read back only where every input its integral reads is the kept one: with any one of them moved, and
    nothing else, the solution is the uncached one on the moved input, not the kept one."""
    moved = {name: _SLOT[name] * 0.9}
    cache = TiltCache()
    kept, plain = _one_slot(cache), _one_slot(**moved)
    assert cache.rows_computed > 0
    assert np.array_equal(_one_slot(cache, **moved), plain)
    assert not np.array_equal(plain, kept), "the moved input moved nothing"


def test_another_lattice_empties_the_cache(antisense):
    """A sweep on another lattice keeps nothing of the last one's: it reads nothing back, and the sweep after it, back on
    the first lattice, integrates every row again."""
    n_grid = int(antisense["kw"]["n_grid"])
    cache = TiltCache()
    _run(antisense, tilt_cache=cache)
    kept = cache.rows_computed
    plain_other = _run(antisense, n_grid=n_grid + 7)
    got = _run(antisense, tilt_cache=cache, n_grid=n_grid + 7)
    assert cache.rows_reused == 0 and cache.rows_computed > 0
    _same(got, plain_other, "on the other lattice")
    _run(antisense, tilt_cache=cache)
    assert (cache.rows_reused, cache.rows_computed) == (0, kept)


def test_the_kept_rows_are_read_at_any_block_split_and_thread_count(antisense):
    """A slot kept by one worker in one block split is read back by another in another: rows kept with the toy cut into
    blocks of two on three threads are read back whole on one, and the belief is the uncached sweep's."""
    kw = {"block_slots": 2, "n_threads": 3}
    plain = _run(antisense, block_slots=None, n_threads=1)
    cache = TiltCache()
    _run(antisense, tilt_cache=cache, **kw)
    kept = cache.rows_computed
    got = _run(antisense, tilt_cache=cache, block_slots=None, n_threads=1)
    assert cache.rows_reused == kept and cache.rows_computed == 0
    _same(got, plain, "read back on one thread")


def test_the_cache_returns_its_memory(antisense):
    """The cache maps its storage and unmaps it whole: it holds memory after a sweep and none once cleared."""
    cache = TiltCache()
    _run(antisense, tilt_cache=cache)
    assert cache.nbytes > 0
    cache.clear()
    assert cache.nbytes == 0


def test_calibration_with_its_cache_is_calibration_without(antisense, monkeypatch):
    """The whole calibration on the antisense toy, its refits reading their rows back from the one cache, gives every field of the
    result to the bit as with no cache at all, and its later sweeps do read rows back."""
    calibrate_mod = sys.modules["rigel.calibration.calibrate"]
    made: list = []

    def keeping():
        made.append(TiltCache())
        return made[-1]

    monkeypatch.setattr(calibrate_mod, "TiltCache", keeping)
    cached = calibrate_mod.calibrate(**antisense["calibrate_kw"])
    assert made and made[0].rows_reused > 0, "no sweep read a row back"
    monkeypatch.setattr(calibrate_mod, "TiltCache", lambda: None)
    uncached = calibrate_mod.calibrate(**antisense["calibrate_kw"])
    for f in fields(cached):
        a, b = getattr(cached, f.name), getattr(uncached, f.name)
        if isinstance(a, np.ndarray):
            assert np.array_equal(a, b, equal_nan=True), f"{f.name} differs"
        elif isinstance(a, float):
            assert a == b or (np.isnan(a) and np.isnan(b)), f"{f.name} differs"
