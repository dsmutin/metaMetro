"""Mandatory checks for adapter and colouring classes (#1354)."""

from __future__ import annotations

from pathlib import Path

import pytest

from metametro.contracts.colour_filter import filter_colours
from metametro.contracts.colouring import colour_cfa
from metametro.contracts.colouring_classes import (
    COLOURING_CLASSES,
    DEFAULT_NAMESPACE_CLASSES,
    declared_classes,
    parent_chain,
)
from metametro.converters.cdbg_to_cfa import cdbg_to_cfa
from metametro.converters.cfa_to_cdbg import cfa_to_cdbg
from metametro.errors import ContractError
from metametro.formats.cdbg.io import dump_cdbg, load_cdbg
from metametro.formats.cfa.io import dump_cfa, load_cfa
from metametro.formats.cfa.model import CfaGraph
from metametro.formats.cfa.validator import validate_cfa

pytestmark = pytest.mark.mandatory


def _graph(node_colors: dict[str, str], palette: list[tuple[int, str, str]]) -> CfaGraph:
    nodes = [{"node_id": node_id, "color_set": node_colors.get(node_id, "")} for node_id in ("a", "b", "c")]
    return CfaGraph(
        metadata={
            "schema_version": "1.0",
            "graph_id": "classes",
            "graph_type": "de_bruijn",
            "k": 3,
            "features": {"node": {"color_set": "color_set"}, "edge": {"orientation": "orientation"}},
        },
        sequences={"a": "ACG", "b": "CGT", "c": "GTA"},
        nodes=nodes,
        edges=[
            {"edge_id": "e1", "source": "a", "target": "b", "orientation": "++"},
            {"edge_id": "e2", "source": "b", "target": "c", "orientation": "++"},
        ],
        colors=[{"color_id": str(i), "namespace": ns, "value": value} for i, ns, value in palette],
        node_header=["node_id", "color_set"],
        edge_header=["edge_id", "source", "target", "orientation"],
    )


def _declare(graph: CfaGraph, *pairs: tuple[str, str]) -> CfaGraph:
    graph.colouring_classes = [{"namespace": ns, "colouring_class": klass} for ns, klass in pairs]
    return graph


def test_four_classes_are_named() -> None:
    assert COLOURING_CLASSES == ("single", "unrelated_set", "graph_linked", "dictionary")
    assert set(DEFAULT_NAMESPACE_CLASSES.values()) <= set(COLOURING_CLASSES)
    assert DEFAULT_NAMESPACE_CLASSES["kraken2"] == "graph_linked"


def test_undeclared_graph_is_unchanged(tmp_path: Path) -> None:
    graph = _graph({"a": "0,1"}, [(0, "sample", "s1"), (1, "sample", "s2")])
    validate_cfa(graph)
    dump_cfa(graph, tmp_path / "cfa")
    assert not (tmp_path / "cfa" / "colouring_classes.tsv").exists()
    assert load_cfa(tmp_path / "cfa").colouring_classes is None


def test_single_rejects_two_colours_of_namespace() -> None:
    palette = [(0, "composition", "cluster_0"), (1, "composition", "cluster_1")]
    validate_cfa(_graph({"a": "0,1"}, palette))
    with pytest.raises(ContractError, match="single"):
        validate_cfa(_declare(_graph({"a": "0,1"}, palette), ("composition", "single")))
    validate_cfa(_declare(_graph({"a": "0", "b": "1"}, palette), ("composition", "single")))


def test_unrelated_set_allows_many_colours() -> None:
    graph = _declare(_graph({"a": "0,1"}, [(0, "sample", "s1"), (1, "sample", "s2")]), ("sample", "unrelated_set"))
    validate_cfa(graph)
    assert declared_classes(graph) == {"sample": "unrelated_set"}


def test_unknown_class_and_duplicate_declaration_are_rejected() -> None:
    palette = [(0, "sample", "s1")]
    with pytest.raises(ContractError, match="unknown colouring class"):
        validate_cfa(_declare(_graph({"a": "0"}, palette), ("sample", "vector")))
    with pytest.raises(ContractError, match="declared twice"):
        validate_cfa(_declare(_graph({"a": "0"}, palette), ("sample", "single"), ("sample", "unrelated_set")))


def test_graph_linked_relations_round_trip_and_parent_chain(tmp_path: Path) -> None:
    palette = [(0, "kraken2", "562"), (1, "kraken2", "561"), (2, "kraken2", "91347")]
    graph = _declare(_graph({"a": "0", "b": "0,1"}, palette), ("kraken2", "graph_linked"))
    graph.color_relations = [
        {"namespace": "kraken2", "child_color_id": "0", "parent_color_id": "1"},
        {"namespace": "kraken2", "child_color_id": "1", "parent_color_id": "2"},
    ]
    validate_cfa(graph)
    assert parent_chain(graph, 0) == [0, 1, 2]
    dump_cfa(graph, tmp_path / "cfa")
    loaded = load_cfa(tmp_path / "cfa")
    assert loaded.color_relations == graph.color_relations
    assert declared_classes(loaded) == {"kraken2": "graph_linked"}

    cdbg = cfa_to_cdbg(loaded)
    dump_cdbg(cdbg, tmp_path / "cdbg")
    loaded_cdbg = load_cdbg(tmp_path / "cdbg")
    assert loaded_cdbg.color_relations == graph.color_relations
    restored = cdbg_to_cfa(loaded_cdbg)
    assert restored.color_relations == graph.color_relations
    assert declared_classes(restored) == {"kraken2": "graph_linked"}


def test_graph_linked_relations_are_checked() -> None:
    palette = [(0, "kraken2", "562"), (1, "kraken2", "561"), (2, "sample", "s1")]
    base = _graph({"a": "0"}, palette)

    def with_relations(rows, declared=(("kraken2", "graph_linked"),)):
        graph = _declare(_graph({"a": "0"}, palette), *declared)
        graph.color_relations = [
            {"namespace": ns, "child_color_id": str(c), "parent_color_id": str(p)} for ns, c, p in rows
        ]
        return graph

    del base
    with pytest.raises(ContractError, match="not declared graph_linked"):
        validate_cfa(with_relations([("kraken2", 0, 1)], declared=(("kraken2", "unrelated_set"),)))
    with pytest.raises(ContractError, match="not a colour of namespace"):
        validate_cfa(with_relations([("kraken2", 0, 2)]))
    with pytest.raises(ContractError, match="cycle"):
        validate_cfa(with_relations([("kraken2", 0, 1), ("kraken2", 1, 0)]))
    with pytest.raises(ContractError, match="two parents"):
        validate_cfa(with_relations([("kraken2", 0, 1), ("kraken2", 0, 2)], declared=(("kraken2", "graph_linked"),)))


def test_dictionary_requires_key_value_and_one_value_per_key() -> None:
    palette = [(0, "attrs", "host=human"), (1, "attrs", "host=mouse"), (2, "attrs", "site=gut")]
    validate_cfa(_declare(_graph({"a": "0,2"}, palette), ("attrs", "dictionary")))
    with pytest.raises(ContractError, match="two values for key"):
        validate_cfa(_declare(_graph({"a": "0,1"}, palette), ("attrs", "dictionary")))
    bad = [(0, "attrs", "human")]
    with pytest.raises(ContractError, match="key=value"):
        validate_cfa(_declare(_graph({"a": "0"}, bad), ("attrs", "dictionary")))


def test_declarations_survive_colouring_and_filter_drops_stale_relations() -> None:
    palette = [(0, "kraken2", "562"), (1, "kraken2", "561"), (2, "sample", "s1")]
    graph = _declare(_graph({"a": "0,2", "b": "1"}, palette), ("kraken2", "graph_linked"))
    graph.color_relations = [{"namespace": "kraken2", "child_color_id": "0", "parent_color_id": "1"}]
    painted = colour_cfa(graph, {"c": [2]}, operation="merge")
    assert declared_classes(painted) == {"kraken2": "graph_linked"}
    assert painted.color_relations == graph.color_relations
    only_sample = filter_colours(graph, namespace="sample")
    assert only_sample.color_relations == []
    assert declared_classes(only_sample) == {"kraken2": "graph_linked"}
