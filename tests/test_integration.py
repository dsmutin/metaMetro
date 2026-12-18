"""Mandatory: integrative path (CLI → baseline)."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from metametro.cli import main

pytestmark = pytest.mark.mandatory


def test_cli_writes_output_file(tmp_path: Path) -> None:
    """CLI writes the Contracts 1–7 JSON result to a file."""
    out = tmp_path / "result.json"
    assert main(["-o", str(out)]) == 0
    payload = json.loads(out.read_text(encoding="utf-8"))
    assert payload["ok"] is True
    assert payload["status"] == "ok"
    assert payload["stages"]["ds_predictions"] > 0
