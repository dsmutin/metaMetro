"""Mandatory: end-to-end Contracts 1–7 pipeline and CLI contract."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from metametro.baseline import run_pipeline
from metametro.cli import main
from metametro.contracts import CONTRACTS
from metametro.errors import ContractError

pytestmark = pytest.mark.mandatory


def test_run_pipeline_keys() -> None:
    """Default run_pipeline executes Contracts 1–7 and returns the documented keys."""
    result = run_pipeline()
    assert set(result) >= {"status", "ok", "input_path", "contracts", "stages", "ds_backend"}
    assert result["status"] == "ok"
    assert result["ok"] is True
    assert result["input_path"] is None
    assert result["contracts"] == dict(CONTRACTS)
    assert result["ds_backend"] == "numpy"
    stages = result["stages"]
    assert stages["reads"] > 0
    assert stages["cfa_nodes"] > 0
    assert stages["cfa_edges"] > 0
    assert stages["cfa_colors"] > 0
    assert stages["cdbg_unitigs"] > 0
    assert stages["cgt_nodes"] == stages["cdbg_unitigs"]
    assert stages["ds_predictions"] == stages["cgt_nodes"]


def test_run_pipeline_with_genome_dir_and_cli(tmp_path: Path) -> None:
    """CLI runs Contracts 1–7 on a FASTA genome directory and writes JSON output."""
    genomes = tmp_path / "genomes"
    genomes.mkdir()
    (genomes / "g1.fna").write_text(">g1\nAAAATTTTACGTACGTACGTACGTCCCCGGGG\n", encoding="utf-8")
    (genomes / "g2.fna").write_text(">g2\nTTTTAAAAACGTACGTACGTACGTGGGGCCCC\n", encoding="utf-8")
    out = tmp_path / "out.json"
    code = main(["--input", str(genomes), "--k", "8", "--epochs", "3", "-o", str(out)])
    assert code == 0
    payload = json.loads(out.read_text(encoding="utf-8"))
    assert payload["status"] == "ok"
    assert payload["ok"] is True
    assert payload["input_path"] == str(genomes)
    assert payload["stages"]["ds_predictions"] == payload["stages"]["cgt_nodes"] > 0


def test_run_pipeline_missing_input_raises(tmp_path: Path) -> None:
    """Missing input_path fails loudly with ContractError."""
    with pytest.raises(ContractError, match="does not exist"):
        run_pipeline(tmp_path / "missing")
