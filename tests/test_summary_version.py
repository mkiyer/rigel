"""Config retirement must honor the summary version bound in the manual."""

import json

import pytest
from rigel import outputs


@pytest.mark.parametrize("schema", [None, 11, 13, 12.0, 12])
def test_only_known_summary_verifies_generated_config(tmp_path, schema):
    cfg = tmp_path / outputs.CONFIG
    cfg.write_text(outputs.CONFIG_HEADER + "quant:\n  threads: 1\n", encoding="utf-8")
    summary = {"config_sha256": outputs.config_digest(cfg)}
    if schema is not None:
        summary["schema_version"] = schema
    marker = tmp_path / outputs.SUMMARY
    marker.write_text(json.dumps(summary), encoding="utf-8")
    before = (cfg.read_bytes(), marker.read_bytes())
    with outputs.exclusive_lock(tmp_path):
        if type(schema) is int and schema == outputs.SUMMARY_SCHEMA_VERSION:
            outputs.begin_run(tmp_path)
            assert not cfg.exists() and not marker.exists()
        else:
            with pytest.raises(outputs.OutputConflictError, match="config"):
                outputs.begin_run(tmp_path)
            assert (cfg.read_bytes(), marker.read_bytes()) == before
