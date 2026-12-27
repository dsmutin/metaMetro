"""Mandatory: phage_10 bubble gold comes from alignment to the pinned genomes (#1176)."""

from __future__ import annotations

import importlib.util
import os
import shutil
from collections import Counter
from pathlib import Path

import pytest

from metametro.bench.bubble_gold import BUBBLE_COLUMNS, alignment_node_species, write_phage_bubbles_by_alignment
from metametro.bench.paths import default_outdir
from metametro.bench.registry import resolve
from metametro.contracts.assembly import load_genomes
from metametro.tables import read_tsv, read_yaml

pytestmark = pytest.mark.mandatory

ROOT = Path(__file__).resolve().parents[1]
GENOMES = ROOT / "docs" / "benchmarks" / "repeat-graph" / "genomes"


def _built() -> Path:
    given = os.environ.get("METAMETRO_PHAGE10_DIR")
    folder = Path(given) if given else default_outdir(resolve("phage_10"))
    manifest = folder / "manifest.yaml"
    if not manifest.is_file() or (read_yaml(manifest) or {}).get("status") != "built":
        pytest.skip("no built phage_10")
    return folder


def test_alignment_maps_nodes_to_every_genome_that_contains_them() -> None:
    genomes = {"G1": "AAAACCCCGGGGTTTT", "G2": "TTTTGGGGCCCCAAAA", "G3": "ACGTACGTACGT"}
    species = {"G1": "1", "G2": "2", "G3": "3"}
    nodes = {
        "forward": "CCCCGGGG",
        "reverse": "CCCCGGGG"[::-1].translate(str.maketrans("ACGT", "TGCA")),
        "shared": "TTTT",
        "absent": "GGATCCAT",
    }
    found = alignment_node_species(nodes, genomes, species)
    assert found["forward"] == ("1",)
    assert found["reverse"] == ("1",)
    assert found["shared"] == ("1", "2")
    assert found["absent"] == ()


def test_alignment_bubbles_are_deterministic_and_in_bubble_format(tmp_path: Path) -> None:
    folder = _built()
    outputs = []
    for name in ("a", "b"):
        copy = tmp_path / name
        shutil.copytree(folder, copy)
        write_phage_bubbles_by_alignment(copy, load_genomes(GENOMES))
        outputs.append((copy / "ground_truth" / "bubbles.tsv").read_bytes())
    assert outputs[0] == outputs[1]
    assert outputs[0] == (folder / "ground_truth" / "bubbles.tsv").read_bytes()
    header, rows = read_tsv(folder / "ground_truth" / "bubbles.tsv")
    assert tuple(header) == tuple(BUBBLE_COLUMNS)
    assert Counter(row["class"] for row in rows) == {"inter_species": 92, "error": 1, "unresolved": 1}


def test_bubbles_are_part_of_the_gold_digest() -> None:
    folder = _built()
    lines = (folder / "gold.sha256").read_text(encoding="utf-8").splitlines()
    assert any(line.endswith("ground_truth/bubbles.tsv") for line in lines)
    manifest = read_yaml(folder / "manifest.yaml")
    assert manifest["gold_sha256"] == resolve("phage_10").canonical_gold


def test_bubbleblower_reads_phage_10_bubbles() -> None:
    sibling = ROOT.parent / "BubbleBlower" / "src"
    if importlib.util.find_spec("bubbleblower") is None and not (sibling / "bubbleblower").is_dir():
        pytest.skip("BubbleBlower is not available")
    if (sibling / "bubbleblower").is_dir():
        import sys

        sys.path.insert(0, str(sibling))
    from bubbleblower.bench_input import load_bench_graph
    from bubbleblower.detect import detect_bubbles

    folder = _built()
    root = folder.parents[4]
    if default_outdir(resolve("phage_10"), root=root) != folder:
        pytest.skip("the built phage_10 is not in the default bench layout")
    _, graph = load_bench_graph("phage_10", namespaces=("composition",), root=root)
    unitig_of = {member: unitig.unitig_id for unitig in graph.cdbg.unitigs for member in unitig.members}
    _, rows = read_tsv(folder / "ground_truth" / "bubbles.tsv")
    detected = {bubble.bubble_id for bubble in detect_bubbles(graph)}
    for row in rows:
        members = [row["source_id"], row["sink_id"], *row["branch_ids"].replace(",", ";").split(";")]
        assert all(member in unitig_of for member in members if member)
    assert {row["bubble_id"] for row in rows} <= detected
