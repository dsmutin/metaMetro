"""Mandatory: the #322 gradient table is reproduced from the committed inputs."""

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
def test_gradient_comparison_matches_committed_tables(tmp_path: Path) -> None:
    out = tmp_path / "cross-assembly-gradients.tsv"
    nodes = tmp_path / "cross-assembly-gradient-nodes.tsv"
    _run("cross_assembly_gradients.py", "--output", str(out), "--nodes-output", str(nodes))
    assert out.read_bytes() == (BENCH / "cross-assembly-gradients.tsv").read_bytes()
    assert nodes.read_bytes() == (BENCH / "cross-assembly-gradient-nodes.tsv").read_bytes()


