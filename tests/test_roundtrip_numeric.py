"""Numeric CFA columns survive CFA -> CDBG -> CFA through the sidecar (#1359)."""

from __future__ import annotations

from metametro.converters.cdbg_to_cfa import cdbg_to_cfa
from metametro.converters.cfa_to_cdbg import cfa_to_cdbg
from metametro.fixtures import chain_cfa, mock_cfa
from metametro.formats.cdbg.io import dump_cdbg, load_cdbg


def _values(rows, key, columns):
    return {row[key]: {name: float(row[name]) for name in columns} for row in rows}


def test_mock_round_trip_keeps_numeric_columns(tmp_path) -> None:
    cfa = mock_cfa()
    cdbg = cfa_to_cdbg(cfa)
    dump_cdbg(cdbg, tmp_path / "cdbg")
    restored = cdbg_to_cfa(load_cdbg(tmp_path / "cdbg"))
    assert _values(restored.nodes, "node_id", ("coverage", "gc", "entropy", "label")) == _values(
        cfa.nodes, "node_id", ("coverage", "gc", "entropy", "label")
    )
    assert _values(restored.edges, "edge_id", ("coverage", "support", "label")) == _values(
        cfa.edges, "edge_id", ("coverage", "support", "label")
    )
    assert restored.metadata["features"]["node"]["coverage"] == "float"
    assert restored.metadata["features"]["node"]["label"] == "int"


def test_carried_layers_are_per_cfa_element() -> None:
    cdbg = cfa_to_cdbg(chain_cfa())
    carried = [layer for layer in cdbg.annotations if layer.namespace == "cfa"]
    assert carried
    assert all(layer.target_type in {"internal_node", "internal_edge", "edge"} for layer in carried)
    assert all(layer.provenance.method == "cfa_to_cdbg" for layer in carried)


def test_cdbg_without_carried_layers_restores_as_before() -> None:
    cdbg = cfa_to_cdbg(mock_cfa())
    cdbg.annotations = []
    restored = cdbg_to_cfa(cdbg)
    assert restored.node_header == ["node_id", "color_set"]


