"""Numeric CFA columns survive CFA -> CDBG -> CFA through the sidecar (#1359)."""

from __future__ import annotations

from metametro.converters.cdbg_to_cfa import cdbg_to_cfa
from metametro.converters.cfa_to_cdbg import cfa_to_cdbg
import pytest

from metametro.fixtures import chain_cfa, mock_cfa
from metametro.formats.cdbg.io import dump_cdbg, load_cdbg

pytestmark = pytest.mark.mandatory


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




def test_chain_round_trip_keeps_edge_columns_split_across_layers(tmp_path) -> None:
    cfa = chain_cfa()
    cdbg = cfa_to_cdbg(cfa)
    kinds = {layer.target_type for layer in cdbg.annotations if layer.namespace == "cfa" and layer.feature == "coverage"}
    assert {"internal_edge", "edge"} <= kinds
    dump_cdbg(cdbg, tmp_path / "cdbg")
    for restored in (cdbg_to_cfa(cdbg), cdbg_to_cfa(load_cdbg(tmp_path / "cdbg"))):
        assert _values(restored.edges, "edge_id", ("coverage", "support", "label")) == _values(
            cfa.edges, "edge_id", ("coverage", "support", "label")
        )
        assert _values(restored.nodes, "node_id", ("coverage",)) == _values(cfa.nodes, "node_id", ("coverage",))


def test_stale_carried_rows_do_not_fail_validation() -> None:
    from metametro.formats.cdbg.validator import validate_cdbg

    cdbg = cfa_to_cdbg(chain_cfa())
    link = cdbg.links[0]
    cdbg.links = cdbg.links[1:]
    validate_cdbg(cdbg)
    assert link.link_id not in {item.link_id for item in cdbg.links}


def test_overlap_is_not_carried_back_into_the_sidecar() -> None:
    once = cfa_to_cdbg(mock_cfa())
    twice = cfa_to_cdbg(cdbg_to_cfa(once))
    keys = lambda g: sorted((l.namespace, l.feature, l.target_type) for l in g.annotations)
    assert keys(once) == keys(twice)
    assert not any(l.feature == "overlap" for l in twice.annotations)
