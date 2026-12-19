"""Configuration validation must precede quantification."""

import pytest

from rigel import cli


@pytest.mark.parametrize("text", ["0", "false", "[]", '""'])
def test_reject_nonmapping_config(tmp_path, text):
    path = tmp_path / "config.yaml"
    path.write_text(text)
    with pytest.raises(ValueError, match="mapping"):
        cli._read_config_file(path, cli.build_quant_defaults())


@pytest.mark.parametrize(
    "pair", ["threads: 1\nthreads: 2", "quant:\n  scan-buffer-size: 2\n  scan_buffer_size: 4"]
)
def test_reject_duplicate_config(tmp_path, pair):
    path = tmp_path / "config.yaml"
    path.write_text(pair)
    with pytest.raises(ValueError, match="duplicate key"):
        cli._read_config_file(path, cli.build_quant_defaults())


def test_config_precedence_and_empty_file(tmp_path):
    path = tmp_path / "config.yaml"
    path.write_text("# empty")
    assert cli._read_config_file(path, cli.build_quant_defaults()) == {}
    path.write_text("threads: 3\nquant:\n  threads: 2")
    assert cli._read_config_file(path, cli.build_quant_defaults())["threads"] == 3


@pytest.mark.parametrize("size", [1e308, 10**400])
def test_reject_impossible_scan_buffer(size):
    with pytest.raises(ValueError, match="buffer size"):
        cli._cli_to_config(size, "gib_to_bytes")


@pytest.mark.parametrize(
    "name,bits",
    [
        ("seed", 64),
        ("threads", 31),
        ("em_iterations", 31),
        ("scan_bgzf_threads", 31),
        ("scan_fragments_per_chunk", 31),
        ("scan_read_name_batch_size", 31),
        ("intron_overhang_tolerance", 31),
        ("calib_refit_iters", 31),
        ("sweep_block_slots", 31),
    ],
)
def test_quant_integer_ranges_before_scan(name, bits):
    from argparse import Namespace

    settings = cli.build_quant_defaults()
    settings[name] = (1 << bits) - 1
    cli.build_pipeline_config(Namespace(**settings))
    settings[name] += 1
    with pytest.raises(ValueError, match="must be <="):
        cli.build_pipeline_config(Namespace(**settings))


def test_auto_threads_follow_the_callers_affinity(monkeypatch):
    import os

    from rigel.config import BamScanConfig

    def unavailable(pid):
        raise OSError("affinity unavailable")

    monkeypatch.setattr(os, "cpu_count", lambda: 64)
    monkeypatch.setattr(os, "sched_getaffinity", lambda pid: {1, 8}, raising=False)
    cfg = BamScanConfig()
    assert cfg.resolved_total_threads() == 2
    assert BamScanConfig(total_threads=3).resolved_total_threads() == 3
    monkeypatch.setattr(os, "sched_getaffinity", unavailable)
    assert cfg.resolved_total_threads() == 64
    monkeypatch.delattr(os, "sched_getaffinity")
    assert cfg.resolved_total_threads() == 64


def test_native_auto_threads_follow_the_callers_affinity():
    import os

    from rigel._solve_impl import CaptureLawPool

    if not hasattr(os, "sched_setaffinity"):
        pytest.skip("needs a per-thread CPU affinity mask")
    original = os.sched_getaffinity(0)
    try:
        os.sched_setaffinity(0, {min(original)})
        with CaptureLawPool(0) as auto, CaptureLawPool(2) as explicit:
            assert auto.n_threads == 1
            assert explicit.n_threads == 2
    finally:
        os.sched_setaffinity(0, original)
