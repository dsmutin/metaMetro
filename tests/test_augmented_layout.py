"""Mandatory: the #331 augmented layout table is reproduced from the committed inputs."""

from __future__ import annotations

import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from metametro.contracts.assembly import directed_bubble_sources, gfa_to_cfa, strand_junction_counts

pytestmark = pytest.mark.mandatory

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "docs" / "benchmarks" / "repeat-graph"
BENCH = ROOT / "docs" / "benchmarks"
needs_minimap2 = pytest.mark.skipif(shutil.which("minimap2") is None, reason="minimap2 is not on PATH")


def _run(script: str, *args: str) -> None:
    done = subprocess.run(
        [sys.executable, str(ROOT / "scripts" / script), *args],
        capture_output=True, text=True, check=False, cwd=ROOT,
    )
    assert done.returncode == 0, done.stderr


@needs_minimap2
def test_augmented_layout_check_matches_committed_table(tmp_path: Path) -> None:
    out = tmp_path / "augmented-layout-check.tsv"
    _run("augmented_layout_check.py", "--output", str(out))
    assert out.read_bytes() == (BENCH / "augmented-layout-check.tsv").read_bytes()
    rows = out.read_text(encoding="utf-8").splitlines()
    header = rows[0].split("\t")
    by_case = {row.split("\t")[0]: dict(zip(header, row.split("\t"))) for row in rows[1:]}
    example = by_case["example_cross_assembly_committed"]
    assert example["origin_filter_recovers_base"] == "True"
    assert example["source_filter_recovers_base"] == "False"
