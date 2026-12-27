"""End-to-end stability tests for external (non-built-in) colouring contracts across CFA <-> CDBG -> CGT -> CSC."""

from __future__ import annotations

import dataclasses
from pathlib import Path

import numpy as np
import pytest

from metametro import (
    cdbg_to_cfa,
    cdbg_to_cgt,
    cfa_to_cdbg,
    csc_from_cgt,
    dump_cdbg,
    dump_cfa,
    dump_cgt,
    load_cdbg,
    load_cfa,
    load_cgt,
    paint_namespace,
    predictions_from_ds,
    run_ds,
    validate_cdbg,
    validate_cfa,
    validate_cgt,
)
from metametro.contracts import (
    colour_and_augment_by_assembly,
    colour_by_evidence_assembly,
    colour_from_calls,
    colour_from_kaiju_file,
    colour_from_kraken2_file,
    colour_from_metax_file,
    colour_from_metax_file_weighted,
)
from metametro.contracts.functional import colour_by_functional_annotation
from metametro.formats.cfa import CfaGraph


def _chain_cfa(*, with_coverage: bool = False) -> CfaGraph:
    s1 = "ACGTTAGCGATGCTAGGCAATCGTACGTTGCTAAGTCGATCCGATGCTAGGCAATCGTAC"
    s2 = s1[-10:] + "CCAGTCATGCGATTCGAGCTAACGTCAGTCGATCGAATCGTAGCTGATCG"
    s3 = s2[-10:] + "TTGCATGCTAGCTAGCGATCGATGCTAGCTAGCATCGATCGTAGCTAGCG"
    s4 = s2[-10:] + "GGCATCGATCGTAGCTAGCTAGCGATCGATGCTAGCTAGCATCGATCGTA"
    node_feats = {"coverage": "float"} if with_coverage else {}
    nodes = [
        {"node_id": nid, **({"coverage": str(cov)} if with_coverage else {})}
        for nid, cov in (("n1", 12.5), ("n2", 14.0), ("n3", 11.2), ("n4", 8.5))
    ]
    node_header = ["node_id", "coverage"] if with_coverage else ["node_id"]
    edges = [
        {"edge_id": "e1", "source": "n1", "target": "n2", "orientation": "++", "overlap": "10"},
        {"edge_id": "e2", "source": "n2", "target": "n3", "orientation": "++", "overlap": "10"},
        {"edge_id": "e3", "source": "n2", "target": "n4", "orientation": "++", "overlap": "10"},
    ]
    return CfaGraph(
        metadata={
            "schema_version": "1.0",
            "graph_id": "ext_chain_cov" if with_coverage else "ext_chain",
            "graph_type": "debruijn",
            "k": 11,
            "features": {"node": node_feats, "edge": {"orientation": "str", "overlap": "int"}},
        },
        sequences={"n1": s1, "n2": s2, "n3": s3, "n4": s4},
        nodes=nodes,
        edges=edges,
        node_header=node_header,
        edge_header=["edge_id", "source", "target", "orientation", "overlap"],
    )


def _assert_full_roundtrip(cfa: CfaGraph, tmp_path: Path, expected_namespaces: set[str], *, expect_weights: bool = False):
    """Validate CFA <-> CDBG -> CGT -> CSC and disk round-trips with zero gold leakage."""
    validate_cfa(cfa)
    dump_cfa(cfa, tmp_path / "cfa")
    cfa2 = load_cfa(tmp_path / "cfa")
    validate_cfa(cfa2)

    cdbg = cfa_to_cdbg(cfa2)
    validate_cdbg(cdbg)
    dump_cdbg(cdbg, tmp_path / "cdbg")
    cdbg2 = load_cdbg(tmp_path / "cdbg")
    validate_cdbg(cdbg2)

    cfa_back = cdbg_to_cfa(cdbg2)
    validate_cfa(cfa_back)
    dump_cfa(cfa_back, tmp_path / "cfa_back")
    cfa_back2 = load_cfa(tmp_path / "cfa_back")
    validate_cfa(cfa_back2)

    cgt = cdbg_to_cgt(cdbg2)
    validate_cgt(cgt)
    dump_cgt(cgt, tmp_path / "cgt")
    cgt2 = load_cgt(tmp_path / "cgt")
    validate_cgt(cgt2)

    # Colour layers must never leak into gold node_labels.
    assert cgt2.node_labels is None
    assert cgt2.node_colors is not None
    assert int(np.count_nonzero(cgt2.node_colors)) > 0

    palette_ns = {row["namespace"] for row in cdbg2.colors}
    assert expected_namespaces.issubset(palette_ns)
    back_ns = {row["namespace"] for row in cfa_back2.colors}
    assert expected_namespaces.issubset(back_ns)

    # Double round-trip CDBG -> CFA -> CDBG -> CGT preserves matrices bit-for-bit.
    cgt_back = cdbg_to_cgt(cfa_to_cdbg(cfa_back2))
    assert np.array_equal(cgt_back.node_colors, cgt2.node_colors)
    if expect_weights:
        assert cgt2.node_color_weights is not None
        assert cgt_back.node_color_weights is not None
        assert np.allclose(cgt_back.node_color_weights, cgt2.node_color_weights)

    csc = csc_from_cgt(cgt2)
    assert len(csc.indptr) == cgt2.node_features.shape[0] + 1

    labeled = dataclasses.replace(
        cgt2, node_labels=np.arange(cgt2.node_features.shape[0], dtype=np.int64) % 2
    )
    preds = predictions_from_ds(run_ds(labeled, epochs=2, seed=0))
    assert len(preds) == cgt2.node_features.shape[0]
    return cdbg2, cgt2


@pytest.mark.mandatory
def test_custom_non_builtin_tool_paint_namespace_and_weights(tmp_path: Path) -> None:
    """Any external tool plugs in via paint_namespace with node/edge colours and fractional weights."""
    base = _chain_cfa()
    g = paint_namespace(
        base,
        node_values={"n1": ["clsA"], "n2": ["clsA", "clsB"], "n3": ["clsB"]},
        edge_values={"e1": ["clsA"], "e2": ["clsB"], "e3": ["clsA", "clsB"]},
        namespace="custom_ext_classifier",
    )
    g.color_weights = [
        {"target_type": "node", "target_id": "n1", "color_id": "0", "weight": "0.2"},
        {"target_type": "node", "target_id": "n2", "color_id": "0", "weight": "0.8"},
        {"target_type": "node", "target_id": "n2", "color_id": "1", "weight": "0.35"},
        {"target_type": "node", "target_id": "n3", "color_id": "1", "weight": "0.9"},
        {"target_type": "edge", "target_id": "e2", "color_id": "1", "weight": "0.65"},
    ]
    cdbg, cgt = _assert_full_roundtrip(g, tmp_path, {"custom_ext_classifier"}, expect_weights=True)
    # n1 and n2 compact into unitig 0: union of colours + mean of fractional weights (0.2, 0.8 -> 0.5).
    assert len(cdbg.unitigs) == 3
    assert np.allclose(cgt.node_color_weights[0], [0.5, 0.35])
    assert cgt.edge_colors is not None and int(np.count_nonzero(cgt.edge_colors)) > 0
    assert cgt.edge_color_weights is not None and np.isclose(cgt.edge_color_weights.max(), 0.65)


@pytest.mark.mandatory
def test_stacked_external_tools_roundtrip(tmp_path: Path) -> None:
    """Kraken 2 + Kaiju + Metax (weighted) + DIAMOND + custom tool stack cleanly across all types."""
    base = _chain_cfa()
    k2 = tmp_path / "out.kraken"
    k2.write_text("C\tn1\t10665\t60\t10665:26\nC\tn2\t10665\t60\t10665:26\nC\tn3\t10760\t60\t10760:26\nU\tn4\t0\t60\t0:26\n")
    kj = tmp_path / "out.kaiju"
    kj.write_text("C\tn1\t10665\nC\tn2\t10665\nC\tn3\t10760\nU\tn4\t0\n")
    mx = tmp_path / "out.metax"
    mx.write_text("n1\t10665\t0.92\nn2\t10665\t0.85\nn3\t10760\t0.77\nn3\t10665\t0.23\n")
    dm = tmp_path / "out.tsv"
    dm.write_text(
        "n1\tUniRef90_P001\t99.0\t20\t0\t0\t1\t60\t1\t20\t1e-10\t80.0\n"
        "n2\tUniRef90_P001\t98.0\t20\t0\t0\t1\t60\t1\t20\t1e-9\t75.0\n"
        "n3\tUniRef90_P002\t95.0\t20\t0\t0\t1\t60\t1\t20\t1e-8\t70.0\n"
    )

    g = colour_from_kraken2_file(base, k2)
    g = colour_from_kaiju_file(g, kj)
    g = colour_from_metax_file(g, mx)
    g = colour_from_metax_file_weighted(g, mx)
    g = colour_by_functional_annotation(g, hits_tsv=dm)
    g = colour_from_calls(g, {"n1": [10665], "n3": [10760]}, namespace="custom_tax_tool")
    g = paint_namespace(g, {"n1": ["A"], "n2": ["B"], "n3": ["A", "B"]}, namespace="my_tool")

    _assert_full_roundtrip(
        g,
        tmp_path / "rt",
        {"kraken2", "kaiju", "metax", "functional", "custom_tax_tool", "my_tool"},
        expect_weights=True,
    )


@pytest.mark.mandatory
def test_cross_assembly_augment_with_typed_coverage_feature(tmp_path: Path) -> None:
    """#1384 regression: colour_and_augment_by_assembly on a CFA with coverage:float validates and converts."""
    base_cov = _chain_cfa(with_coverage=True)
    ev_aug = {
        "c1": base_cov.sequences["n1"] + base_cov.sequences["n2"][10:],
        "c_new": "ATATATATATGCGCGCGCGCATATATATATGCGCGCGCGCATATATATATGCGCGCGCGC",
    }
    coloured = colour_by_evidence_assembly(base_cov, ev_aug, backend="kmer_containment", params={"k": 15})
    _assert_full_roundtrip(coloured, tmp_path / "col", {"evidence_support"})

    res = colour_and_augment_by_assembly(
        base_cov,
        ev_aug,
        backend="kmer_containment",
        params={"k": 15},
        min_unaligned=50,
    )
    ev_nodes = [r for r in res.augmented.nodes if r.get("origin") == "evidence"]
    assert len(ev_nodes) >= 1
    assert all(r["coverage"] == "0.0" for r in ev_nodes)
    _assert_full_roundtrip(res.augmented, tmp_path / "aug", {"assembly_source", "evidence_support"})


@pytest.mark.mandatory
def test_augment_cfa_typed_defaults_for_int_orientation_insert_bridge_and_evidence_graph() -> None:
    """#1384: _default_row populates int/float/orientation on insert nodes, bridges, and evidence_graph edges."""
    from metametro.contracts.cross_assembly import _default_row, augment_cfa

    row = _default_row(
        ["id", "f", "i", "o", "s"],
        {"f": "float", "i": "int", "o": "orientation", "s": "str"},
    )
    assert row == {"id": "", "f": "0.0", "i": "0", "o": "++", "s": ""}

    s1 = "ACGTTAGCGATGCTAGGCAATCGTACGTTGCTAAGTCGATCCGATGCTAGGCAATCGTAC"
    s2 = "CCAGTCATGCGATTCGAGCTAACGTCAGTCGATCGAATCGTAGCTGATCGGCTAGCTAGC"
    base = CfaGraph(
        metadata={
            "schema_version": "1.0",
            "graph_id": "typed_base",
            "graph_type": "debruijn",
            "k": 11,
            "features": {
                "node": {"coverage": "float", "rank": "int"},
                "edge": {"orientation": "orientation", "overlap": "int", "edge_weight": "int"},
            },
        },
        sequences={"n1": s1, "n2": s2},
        nodes=[
            {"node_id": "n1", "coverage": "5.0", "rank": "1"},
            {"node_id": "n2", "coverage": "6.0", "rank": "2"},
        ],
        edges=[],
        node_header=["node_id", "coverage", "rank"],
        edge_header=["edge_id", "source", "target", "orientation", "overlap", "edge_weight"],
    )
    ins_seq = "TTGGCCAATTGGCCAATTGGCCAATTGGCCAATTGGCCAATTGGCCAATTGGCCAATTGGCCAA"
    ev_c1 = s1 + ins_seq + s2
    ev_u1 = "TATATACGCGCGTATATACGCGCGTATATACGCGCGTATATACGCGCGTATATACGCGCGTATA"
    ev_u2 = "CGCGCGTATATACGCGCGTATATACGCGCGTATATACGCGCGTATATACGCGCGTATATACGCG"
    ev_graph = CfaGraph(
        metadata={
            "schema_version": "1.0",
            "graph_id": "ev_g",
            "graph_type": "debruijn",
            "k": 11,
            "features": {"node": {}, "edge": {"orientation": "str", "overlap": "int"}},
        },
        sequences={"u1": ev_u1, "u2": ev_u2},
        nodes=[{"node_id": "u1"}, {"node_id": "u2"}],
        edges=[{"edge_id": "ge1", "source": "u1", "target": "u2", "orientation": "++", "overlap": "0"}],
        node_header=["node_id"],
        edge_header=["edge_id", "source", "target", "orientation", "overlap"],
    )
    aug = augment_cfa(
        base,
        {"c1": ev_c1, "u1": ev_u1, "u2": ev_u2},
        backend="kmer_containment",
        params={"k": 15},
        max_direct_gap=20,
        min_unaligned=50,
        evidence_graph=ev_graph,
    )
    validate_cfa(aug)
    insert_nodes = [r for r in aug.nodes if r["node_id"].startswith("ev_insert_")]
    bridged_edges = [e for e in aug.edges if e.get("origin") == "bridged"]
    ev_edges = [e for e in aug.edges if e.get("origin") == "evidence"]
    assert len(insert_nodes) == 1 and insert_nodes[0]["rank"] == "0" and insert_nodes[0]["coverage"] == "0.0"
    assert len(bridged_edges) == 2 and all(e["edge_weight"] == "0" for e in bridged_edges)
    assert len(ev_edges) == 1 and ev_edges[0]["edge_weight"] == "0"
