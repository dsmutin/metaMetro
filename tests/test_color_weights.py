"""Mandatory checks for colour weights and weighted Kraken2 colouring (#1355)."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from metametro.contracts.classifiers import (
    colour_from_kraken2_file,
    colour_from_kraken2_file_weighted,
    parse_kraken2_hits,
    parse_kraken2_output,
)
from metametro.contracts.colour_filter import filter_colours
from metametro.converters.cdbg_to_cfa import cdbg_to_cfa
from metametro.converters.cdbg_to_cgt import cdbg_to_cgt
from metametro.converters.cfa_to_cdbg import cfa_to_cdbg
from metametro.errors import ContractError
from metametro.formats.cdbg.io import dump_cdbg, load_cdbg
from metametro.formats.cfa.io import dump_cfa, load_cfa
from metametro.formats.cfa.model import CfaGraph

pytestmark = pytest.mark.mandatory

PIN = Path(__file__).resolve().parents[1] / "src/metametro/bench/data/pins/phage_species_5_x10/kraken2/nodes.kraken"


def _graph() -> CfaGraph:
    return CfaGraph(
        metadata={"schema_version": "1.0", "graph_id": "weights", "graph_type": "de_bruijn", "k": 3},
        sequences={"n1": "ACG", "n2": "CGT", "n3": "GTA"},
        nodes=[{"node_id": "n1"}, {"node_id": "n2"}, {"node_id": "n3"}],
        edges=[
            {"edge_id": "e1", "source": "n1", "target": "n2"},
            {"edge_id": "e2", "source": "n2", "target": "n3"},
        ],
        node_header=["node_id"],
        edge_header=["edge_id", "source", "target"],
    )


def _kraken(tmp_path: Path) -> Path:
    path = tmp_path / "nodes.kraken"
    path.write_text(
        "C\tn1\t11\t9\t11:6 12:2 0:2\n"
        "C\tn2\t11\t9\t11:3 12:6\n"
        "U\tn3\t0\t9\t0:9\n",
        encoding="utf-8",
    )
    return path


def test_hitlist_share_counts_unclassified_kmers(tmp_path: Path) -> None:
    hits = parse_kraken2_hits(_kraken(tmp_path))
    assert hits["n1"] == pytest.approx({11: 0.6, 12: 0.2})
    assert hits["n2"] == pytest.approx({11: 1 / 3, 12: 2 / 3})
    assert hits["n3"] == {}
    assert parse_kraken2_output(_kraken(tmp_path)) == {"n1": [11, 12], "n2": [11, 12], "n3": []}


def test_pinned_output_shares_are_fractions() -> None:
    hits = parse_kraken2_hits(PIN)
    assert len(hits) == 983
    assert all(0.0 < share <= 1.0 for values in hits.values() for share in values.values())
    assert all(sum(values.values()) <= 1.0 + 1e-9 for values in hits.values())


def test_weighted_colouring_matches_plain_colours_and_stores_weights(tmp_path: Path) -> None:
    path = _kraken(tmp_path)
    plain = colour_from_kraken2_file(_graph(), path)
    weighted = colour_from_kraken2_file_weighted(_graph(), path)
    assert [row["color_set"] for row in weighted.nodes] == [row["color_set"] for row in plain.nodes]
    assert weighted.colors == plain.colors
    ids = {row["value"]: row["color_id"] for row in weighted.colors or []}
    rows = {(r["target_type"], r["target_id"], r["color_id"]): float(r["weight"]) for r in weighted.color_weights or []}
    assert rows[("node", "n1", ids["11"])] == pytest.approx(0.6)
    assert rows[("node", "n2", ids["12"])] == pytest.approx(2 / 3, abs=1e-6)
    assert rows[("edge", "e1", ids["11"])] == pytest.approx(1 / 3, abs=1e-6)
    assert rows[("edge", "e1", ids["12"])] == pytest.approx(0.2)
    assert not any(key[1] == "n3" or key[1] == "e2" for key in rows)


def test_weights_round_trip_through_cdbg_and_reach_cgt(tmp_path: Path) -> None:
    weighted = colour_from_kraken2_file_weighted(_graph(), _kraken(tmp_path))
    dump_cfa(weighted, tmp_path / "cfa")
    loaded = load_cfa(tmp_path / "cfa")
    assert loaded.color_weights == weighted.color_weights
    cdbg = cfa_to_cdbg(loaded)
    dump_cdbg(cdbg, tmp_path / "cdbg")
    loaded_cdbg = load_cdbg(tmp_path / "cdbg")
    assert loaded_cdbg.color_weights == weighted.color_weights
    assert cdbg_to_cfa(loaded_cdbg).color_weights == weighted.color_weights

    cgt = cdbg_to_cgt(loaded_cdbg)
    assert cgt.node_color_weights is not None and cgt.edge_color_weights is not None
    assert cgt.node_color_weights.shape == cgt.node_colors.shape
    assert cgt.edge_color_weights.shape == cgt.edge_colors.shape
    assert 0.0 < float(cgt.node_color_weights.max()) <= 1.0
    assert np.count_nonzero(cgt.node_color_weights) > 0
    assert cdbg_to_cgt(cfa_to_cdbg(colour_from_kraken2_file(_graph(), _kraken(tmp_path)))).node_color_weights is None


def test_graph_without_weights_file_loads_unchanged(tmp_path: Path) -> None:
    dump_cfa(_graph(), tmp_path / "cfa")
    assert not (tmp_path / "cfa" / "color_weights.tsv").exists()
    assert load_cfa(tmp_path / "cfa").color_weights is None


def test_invalid_weights_are_rejected(tmp_path: Path) -> None:
    weighted = colour_from_kraken2_file_weighted(_graph(), _kraken(tmp_path))
    good = [dict(row) for row in weighted.color_weights or []]

    def check(rows, match):
        weighted.color_weights = rows
        with pytest.raises(ContractError, match=match):
            dump_cfa(weighted, tmp_path / "bad")

    check([dict(good[0], weight="1.5")], "in \\[0, 1\\]")
    check([dict(good[0], target_id="missing")], "unknown node")
    check([dict(good[0], color_id="999")], "is not on node")
    check([good[0], dict(good[0])], "given twice")
    check([dict(good[0], target_type="unitig")], "target_type")


def test_filter_drops_weights_of_removed_colours(tmp_path: Path) -> None:
    weighted = colour_from_kraken2_file_weighted(_graph(), _kraken(tmp_path))
    ids = {row["value"]: row["color_id"] for row in weighted.colors or []}
    kept = filter_colours(weighted, color_ids=[int(ids["11"])])
    assert kept.color_weights
    assert {row["color_id"] for row in kept.color_weights} == {ids["11"]}


def test_edit_removal_drops_weights_of_removed_targets(tmp_path: Path) -> None:
    from metametro.edits import EditProposal, GraphEdit, apply_edit_proposal

    weighted = colour_from_kraken2_file_weighted(_graph(), _kraken(tmp_path))
    cdbg = cfa_to_cdbg(weighted)
    assert cdbg.color_weights
    unitig_id = cdbg.unitigs[0].unitig_id
    edit = GraphEdit(
        edit_id="d1",
        operation="remove_node",
        target=unitig_id,
        secondary_target=None,
        parameters={},
        reason="test",
        confidence=0.5,
        model_id="fixture",
        model_version="0",
    )
    updated = apply_edit_proposal(EditProposal(proposal_id="p1", edits=(edit,), source="test"), cdbg)
    assert updated.color_weights == []


def test_cgt_unitig_weight_is_mean_of_member_weights(tmp_path: Path) -> None:
    weighted = colour_from_kraken2_file_weighted(_graph(), _kraken(tmp_path))
    cdbg = cfa_to_cdbg(weighted)
    cgt = cdbg_to_cgt(cdbg)
    ids = {row["value"]: int(row["color_id"]) for row in weighted.colors or []}
    column = {color_id: index for index, color_id in enumerate(cgt.color_ids)}
    dense = {row["source_id"]: row["dense_id"] for row in cgt.mapping}
    stored = {
        (row["target_id"], int(row["color_id"])): float(row["weight"])
        for row in weighted.color_weights or []
        if row["target_type"] == "node"
    }
    checked = 0
    for unitig in cdbg.unitigs:
        for color_id in unitig.color_ids:
            present = [stored[(m, color_id)] for m in unitig.members if (m, color_id) in stored]
            expected = sum(present) / len(present) if present else 0.0
            got = float(cgt.node_color_weights[dense[unitig.unitig_id], column[color_id]])
            assert got == pytest.approx(expected, abs=1e-6)
            checked += 1
    assert checked > 0
    assert ids
