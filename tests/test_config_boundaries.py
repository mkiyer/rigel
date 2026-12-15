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
