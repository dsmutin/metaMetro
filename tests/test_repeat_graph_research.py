"""Mandatory: the #319 research tables are reproduced from the committed inputs."""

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


def test_recorded_flye_graphs_load_and_keep_their_structure() -> None:
    expected = {
        ("ont400", "graph_before_rr.gfa"): (18, 7, 0),
        ("ont400", "assembly_graph.gfa"): (16, 3, 0),
        ("ont4000", "graph_before_rr.gfa"): (11, 14, 3),
        ("ont4000", "assembly_graph.gfa"): (5, 8, 0),
    }
    for (folder, name), (segments, links, branches) in expected.items():
        graph = gfa_to_cfa(DATA / folder / name, graph_id="research")
        assert (len(graph.nodes), len(graph.edges)) == (segments, links)
        assert strand_junction_counts(graph.edges)["branch_nodes"] == branches
        assert "coverage" in graph.node_header, "Flye dp tag is stored as coverage"
    before = gfa_to_cfa(DATA / "ont4000" / "graph_before_rr.gfa", graph_id="research")
    assert len(directed_bubble_sources(before.edges)) == 2


def _run(script: str, *args: str) -> None:
    done = subprocess.run(
        [sys.executable, str(ROOT / "scripts" / script), *args],
        capture_output=True, text=True, check=False, cwd=ROOT,
    )
    assert done.returncode == 0, done.stderr



@needs_minimap2
def test_repeat_graph_comparison_matches_committed_tables(tmp_path: Path) -> None:
    out = tmp_path / "repeat-graph-comparison.tsv"
    mapping = tmp_path / "repeat-graph-segment-mapping.tsv"
    _run("repeat_graph_comparison.py", "--output", str(out), "--mapping-output", str(mapping))
    assert out.read_bytes() == (BENCH / "repeat-graph-comparison.tsv").read_bytes()
    assert mapping.read_bytes() == (BENCH / "repeat-graph-segment-mapping.tsv").read_bytes()


