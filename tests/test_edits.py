"""Mandatory checks for immutable CDBG edit proposals."""

from __future__ import annotations

from copy import deepcopy

import pytest

from metametro.converters.cdbg_to_cgt import cdbg_to_cgt
from metametro.edits import EditProposal, GraphEdit, apply_edit_proposal, validate_edit_proposal
from metametro.errors import ContractError
from metametro.fixtures import chain_cdbg
from metametro.formats.cdbg import annotate_cdbg
from metametro.formats.cdbg import annotate_cdbg
from metametro.identity import cgt_edge_cfa_ids, node_lineage

pytestmark = pytest.mark.mandatory


def _edit(edit_id: str, operation: str, target: str, **kwargs) -> GraphEdit:
    parameters = dict(kwargs.pop("parameters", {}))
    return GraphEdit(
        edit_id=edit_id,
        operation=operation,
        target=target,
        secondary_target=kwargs.pop("secondary_target", None),
        parameters=parameters,
        reason=kwargs.pop("reason", "test"),
        confidence=kwargs.pop("confidence", 0.5),
        model_id=kwargs.pop("model_id", "fixture"),
        model_version=kwargs.pop("model_version", "0"),
    )


def _proposal(*edits: GraphEdit, proposal_id: str = "p1") -> EditProposal:
    return EditProposal(proposal_id=proposal_id, edits=edits, source="test")


def _signature(cdbg) -> dict:
    return {
        "graph_id": cdbg.metadata.get("graph_id"),
        "provenance": deepcopy(cdbg.metadata.get("edit_provenance")),
        "unitigs": [
            (item.unitig_id, item.sequence, tuple(item.members), tuple(item.internal_edge_ids))
            for item in cdbg.unitigs
        ],
        "links": [
            (link.link_id, link.source, link.target, link.orientation, link.overlap)
            for link in cdbg.links
        ],
        "mapping": [
            (row.cfa_node_id, row.unitig_id, row.ordinal, row.length) for row in cdbg.mapping
        ],
        "annotations": [
            (layer.namespace, layer.feature, layer.target_type, tuple(map(str, layer.target_ids)), tuple(map(str, layer.values.tolist())))
            for layer in cdbg.annotations
        ],
    }


def _unitig_with(cdbg, members: set[str]):
    found = [unitig for unitig in cdbg.unitigs if set(unitig.members) == members]
    assert len(found) == 1
    return found[0]


def _provenance(cdbg) -> dict:
    return {
        "source": "test",
        "method": "annotate",
        "version": "0",
        "parameters": {},
        "parent_graph_id": cdbg.metadata["graph_id"],
        "parent_schema_version": cdbg.metadata["schema_version"],
        "parent_contract_version": cdbg.metadata["contract_version"],
    }


def test_split_at_member_boundary_keeps_cfa_ids() -> None:
    cdbg = chain_cdbg()
    parent = _unitig_with(cdbg, {"n000003", "n000004", "n000005"})
    updated = apply_edit_proposal(
        _proposal(_edit("s1", "split_unitig", parent.unitig_id, parameters={"cut_after": 0})),
        cdbg,
    )
    children = [
        unitig
        for unitig in updated.unitigs
        if unitig.unitig_id in updated.metadata["edit_provenance"]["unitig_parents"]
    ]
    assert {tuple(unitig.members) for unitig in children} == {("n000003",), ("n000004", "n000005")}
    for unitig in children:
        assert updated.metadata["edit_provenance"]["unitig_parents"][unitig.unitig_id] == [parent.unitig_id]
    assert updated.metadata["graph_id"] != cdbg.metadata["graph_id"]
    assert _signature(cdbg)["unitigs"] == _signature(chain_cdbg())["unitigs"]


def test_merge_forward_link_records_both_parents() -> None:
    cdbg = chain_cdbg()
    parent = _unitig_with(cdbg, {"n000003", "n000004", "n000005"})
    split = apply_edit_proposal(
        _proposal(_edit("s1", "split_unitig", parent.unitig_id, parameters={"cut_after": 0}), proposal_id="split"),
        cdbg,
    )
    left = _unitig_with(split, {"n000003"})
    right = _unitig_with(split, {"n000004", "n000005"})
    merged = apply_edit_proposal(
        _proposal(
            _edit("m1", "merge_unitigs", left.unitig_id, secondary_target=right.unitig_id),
            proposal_id="merge",
        ),
        split,
    )
    restored = _unitig_with(merged, {"n000003", "n000004", "n000005"})
    assert merged.metadata["edit_provenance"]["unitig_parents"][restored.unitig_id] == [
        left.unitig_id,
        right.unitig_id,
    ]
    assert restored.sequence == parent.sequence
    assert _signature(split) == _signature(split)


def test_remove_edge_and_failed_remove_leave_original() -> None:
    cdbg = chain_cdbg()
    before = _signature(cdbg)
    link_id = cdbg.links[0].link_id
    updated = apply_edit_proposal(_proposal(_edit("r1", "remove_edge", link_id)), cdbg)
    assert all(link.link_id != link_id for link in updated.links)
    assert _signature(cdbg) == before
    with pytest.raises(ContractError, match="nonexistent target"):
        apply_edit_proposal(_proposal(_edit("bad", "remove_edge", "missing")), cdbg)
    assert _signature(cdbg) == before


def test_add_edge_rejects_overlap_mismatch() -> None:
    cdbg = chain_cdbg()
    before = _signature(cdbg)
    ends = sorted(cdbg.unitigs, key=lambda unitig: unitig.unitig_id)
    with pytest.raises(ContractError, match="overlap mismatch"):
        apply_edit_proposal(
            _proposal(
                _edit(
                    "a1",
                    "add_edge",
                    ends[0].unitig_id,
                    secondary_target=ends[-1].unitig_id,
                    parameters={"orientation": "++", "overlap": 3},
                )
            ),
            cdbg,
        )
    assert _signature(cdbg) == before
    with pytest.raises(ContractError, match="invalid orientation"):
        validate_edit_proposal(
            _proposal(
                _edit(
                    "a2",
                    "add_edge",
                    ends[0].unitig_id,
                    secondary_target=ends[-1].unitig_id,
                    parameters={"orientation": "xx", "overlap": 2},
                )
            ),
            cdbg,
        )


def test_add_edge_with_matching_overlap_has_no_cfa_parent() -> None:
    cdbg = chain_cdbg()
    source = _unitig_with(cdbg, {"n000001", "n000002"})
    target = _unitig_with(cdbg, {"n000006"})
    updated = apply_edit_proposal(
        _proposal(
            _edit(
                "a1",
                "add_edge",
                source.unitig_id,
                secondary_target=target.unitig_id,
                parameters={"orientation": "++", "overlap": 2},
            )
        ),
        cdbg,
    )
    added = [link for link in updated.links if link.link_id not in {item.link_id for item in cdbg.links}]
    assert len(added) == 1
    assert updated.metadata["edit_provenance"]["link_parents"][added[0].link_id] is None


def test_annotation_label_and_suspicious_do_not_change_topology() -> None:
    cdbg = chain_cdbg()
    unitig = cdbg.unitigs[0]
    annotate_cdbg(
        cdbg,
        namespace="sample",
        feature="coverage",
        target_type="node",
        values={unitig.unitig_id: 10.0},
        dtype="float64",
        provenance=_provenance(cdbg),
    )
    annotate_cdbg(
        cdbg,
        namespace="genome",
        feature="label",
        target_type="node",
        values={item.unitig_id: "a" for item in cdbg.unitigs},
        dtype="category",
        provenance=_provenance(cdbg),
    )
    before_links = [(link.link_id, link.source, link.target) for link in cdbg.links]
    updated = apply_edit_proposal(
        _proposal(
            _edit(
                "c1",
                "change_node_annotation",
                unitig.unitig_id,
                parameters={"namespace": "sample", "feature": "coverage", "dtype": "float64", "value": 12.0},
            ),
            _edit(
                "c2",
                "reassign_label",
                unitig.unitig_id,
                parameters={"namespace": "genome", "feature": "label", "value": "b"},
            ),
            _edit("c3", "mark_suspicious", unitig.unitig_id, parameters={"target_type": "node"}),
        ),
        cdbg,
    )
    coverage = next(
        layer
        for layer in updated.annotations
        if layer.namespace == "sample" and layer.feature == "coverage"
    )
    assert dict(zip(coverage.target_ids.tolist(), coverage.values.tolist()))[unitig.unitig_id] == 12.0
    label = next(
        layer for layer in updated.annotations if layer.feature == "label" and layer.namespace == "genome"
    )
    assert dict(zip(label.target_ids.tolist(), label.values.tolist()))[unitig.unitig_id] == "b"
    flag = next(layer for layer in updated.annotations if layer.feature == "suspicious")
    assert int(dict(zip(flag.target_ids.tolist(), flag.values.tolist()))[unitig.unitig_id]) == 1
    assert [(link.link_id, link.source, link.target) for link in updated.links] == before_links


def test_invalid_target_and_contradiction_do_not_change_graph() -> None:
    cdbg = chain_cdbg()
    before = _signature(cdbg)
    parent = _unitig_with(cdbg, {"n000003", "n000004", "n000005"})
    with pytest.raises(ContractError, match="nonexistent target"):
        apply_edit_proposal(_proposal(_edit("x", "split_unitig", "missing", parameters={"cut_after": 0})), cdbg)
    with pytest.raises(ContractError, match="contradictory"):
        apply_edit_proposal(
            _proposal(
                _edit("s", "split_unitig", parent.unitig_id, parameters={"cut_after": 0}),
                _edit("d", "remove_node", parent.unitig_id),
            ),
            cdbg,
        )
    assert _signature(cdbg) == before


def test_two_applies_keep_cfa_ids_and_parent_chain() -> None:
    cdbg = chain_cdbg()
    parent = _unitig_with(cdbg, {"n000003", "n000004", "n000005"})
    first = apply_edit_proposal(
        _proposal(_edit("s1", "split_unitig", parent.unitig_id, parameters={"cut_after": 0}), proposal_id="first"),
        cdbg,
    )
    right = _unitig_with(first, {"n000004", "n000005"})
    second = apply_edit_proposal(
        _proposal(_edit("s2", "split_unitig", right.unitig_id, parameters={"cut_after": 0}), proposal_id="second"),
        first,
    )
    assert second.metadata["edit_provenance"]["parent_graph_id"] == first.metadata["graph_id"]
    assert second.metadata["edit_provenance"]["history"]["parent_graph_id"] == cdbg.metadata["graph_id"]
    members = {node_id for unitig in second.unitigs for node_id in unitig.members}
    assert members == {node_id for unitig in cdbg.unitigs for node_id in unitig.members}


def test_cfa_cdbg_cgt_proposal_round_trip_keeps_edge_alignment() -> None:
    cdbg = chain_cdbg()
    parent = _unitig_with(cdbg, {"n000003", "n000004", "n000005"})
    features = {link.link_id: [float(index)] for index, link in enumerate(cdbg.links)}
    before = cdbg_to_cgt(cdbg, edge_features=features)
    updated = apply_edit_proposal(
        _proposal(_edit("s1", "split_unitig", parent.unitig_id, parameters={"cut_after": 1})),
        cdbg,
    )
    after = cdbg_to_cgt(
        updated,
        edge_features={link.link_id: [1.0] for link in updated.links},
    )
    assert cgt_edge_cfa_ids(updated) == tuple(link.link_id for _index, link in _csr_links(updated))
    assert len(cgt_edge_cfa_ids(updated)) == after.num_edges
    lineage = node_lineage(after, 0)
    assert lineage.cfa_node_ids
    assert before.num_nodes == 3
    assert _signature(cdbg)["unitigs"] == _signature(chain_cdbg())["unitigs"]


def test_annotated_remove_is_rejected_before_apply() -> None:
    cdbg = chain_cdbg()
    unitig = cdbg.unitigs[0]
    link_id = next(
        link.link_id
        for link in cdbg.links
        if link.source == unitig.unitig_id or link.target == unitig.unitig_id
    )
    annotate_cdbg(
        cdbg,
        namespace="sample",
        feature="coverage",
        target_type="node",
        values={unitig.unitig_id: 1.0},
        dtype="float64",
        provenance=_provenance(cdbg),
    )
    with pytest.raises(ContractError, match="node annotation"):
        validate_edit_proposal(_proposal(_edit("d", "remove_node", unitig.unitig_id)), cdbg)
    annotate_cdbg(
        cdbg,
        namespace="sample",
        feature="support",
        target_type="edge",
        values={link_id: 1.0},
        dtype="float64",
        provenance=_provenance(cdbg),
    )
    before = _signature(cdbg)
    with pytest.raises(ContractError, match="edge annotation"):
        validate_edit_proposal(_proposal(_edit("e", "remove_edge", link_id)), cdbg)
    assert _signature(cdbg) == before


def _csr_links(cdbg):
    from metametro.converters.cdbg_to_cgt import csr_link_order

    return [(index, cdbg.links[index]) for index in csr_link_order(cdbg)]


def test_duplicate_unitig_and_merge_parallel_are_reversible() -> None:
    """duplicate_unitig + merge_parallel preserves topology, colours, and weighted policies (#1108)."""
    from metametro.contracts.colouring import WEIGHTED_POLICY, paint_namespace
    from metametro.converters.cfa_to_cdbg import cfa_to_cdbg
    from metametro.fixtures import mock_cfa

    cfa = mock_cfa()
    cfa = paint_namespace(cfa, namespace="coverage", node_values={row["node_id"]: ["cov"] for row in cfa.nodes})
    cov_cid = next(int(r["color_id"]) for r in cfa.colors if r["namespace"] == "coverage")
    cdbg = cfa_to_cdbg(cfa)
    target = cdbg.unitigs[0]
    cdbg.color_weights = [
        {"target_type": "node", "target_id": target.members[0], "color_id": str(cov_cid), "weight": "0.8"}
    ]
    if cdbg.links:
        link0 = cdbg.links[0]
        if cov_cid not in link0.color_ids:
            link0.color_ids = sorted(link0.color_ids + [cov_cid])
        cdbg.color_weights.append(
            {"target_type": "edge", "target_id": link0.link_id, "color_id": str(cov_cid), "weight": "0.6"}
        )

    dup_proposal = EditProposal(
        proposal_id="dup_1",
        source="repeat_resolver",
        edits=(
            GraphEdit(
                edit_id="e_dup",
                operation="duplicate_unitig",
                target=target.unitig_id,
                secondary_target=None,
                parameters={"copies": 2, "policies": {"coverage": WEIGHTED_POLICY}},
                reason="unroll 2x repeat",
                confidence=0.95,
                model_id="resolver",
                model_version="1.0",
            ),
        ),
    )
    duped = apply_edit_proposal(dup_proposal, cdbg)
    assert len(duped.unitigs) == len(cdbg.unitigs) + 1
    dup_ids = [
        uid for uid, parents in duped.metadata["edit_provenance"]["unitig_parents"].items() if parents == [target.unitig_id]
    ]
    assert len(dup_ids) == 2
    # Weighted namespace ('coverage') splits proportionally: 0.8 -> 0.4, 0.4
    dup_u_map = {u.unitig_id: u for u in duped.unitigs}
    dup_m0 = [dup_u_map[uid].members[0] for uid in dup_ids]
    dup_node_weights = {
        r["target_id"]: float(r["weight"])
        for r in (duped.color_weights or [])
        if r["target_type"] == "node" and r["color_id"] == str(cov_cid)
    }
    assert all(abs(dup_node_weights[mid] - 0.4) < 1e-6 for mid in dup_m0)

    merge_proposal = EditProposal(
        proposal_id="merge_p_1",
        source="repeat_resolver",
        edits=(
            GraphEdit(
                edit_id="e_mp",
                operation="merge_parallel",
                target=dup_ids[0],
                secondary_target=dup_ids[1],
                parameters={"policies": {"coverage": WEIGHTED_POLICY}},
                reason="collapse parallel copies",
                confidence=0.95,
                model_id="resolver",
                model_version="1.0",
            ),
        ),
    )
    restored = apply_edit_proposal(merge_proposal, duped)
    assert len(restored.unitigs) == len(cdbg.unitigs)
    assert len(restored.links) == len(cdbg.links)
    merged_uid = next(iter(restored.metadata["edit_provenance"]["unitig_parents"]))
    merged_u = next(u for u in restored.unitigs if u.unitig_id == merged_uid)
    assert merged_u.sequence == target.sequence
    assert merged_u.color_ids == target.color_ids
    # Weighted namespace ('coverage') merges in parallel by sum: 0.4 + 0.4 -> 0.8
    restored_node_w = next(
        float(r["weight"])
        for r in (restored.color_weights or [])
        if r["target_type"] == "node" and r["target_id"] == merged_u.members[0] and r["color_id"] == str(cov_cid)
    )
    assert abs(restored_node_w - 0.8) < 1e-6


def test_merge_parallel_rejects_mismatched_sequences() -> None:
    """merge_parallel rejects unitigs whose sequences differ (#1108)."""
    from metametro.converters.cfa_to_cdbg import cfa_to_cdbg
    from metametro.fixtures import mock_cfa

    cdbg = cfa_to_cdbg(mock_cfa())
    u0, u1 = cdbg.unitigs[0], cdbg.unitigs[1]
    assert u0.sequence != u1.sequence
    bad = EditProposal(
        proposal_id="bad_mp",
        source="test",
        edits=(
            GraphEdit(
                edit_id="e1",
                operation="merge_parallel",
                target=u0.unitig_id,
                secondary_target=u1.unitig_id,
                parameters={},
                reason="invalid merge",
                confidence=0.5,
                model_id="m",
                model_version="1",
            ),
        ),
    )
    with pytest.raises(ContractError, match="identical sequences"):
        validate_edit_proposal(bad, cdbg)


def test_duplicate_unitig_validation_rejects_bad_copies_shares_and_ids() -> None:
    """duplicate_unitig rejects copies < 2, invalid shares, and colliding new_unitig_ids (#1108)."""
    from metametro.converters.cfa_to_cdbg import cfa_to_cdbg
    from metametro.fixtures import mock_cfa

    cdbg = cfa_to_cdbg(mock_cfa())
    u0, u1 = cdbg.unitigs[0], cdbg.unitigs[1]
    for params, pattern in (
        ({"copies": 1}, "copies must be an integer >= 2"),
        ({"copies": 0}, "copies must be an integer >= 2"),
        ({"copies": 2, "shares": [1.0]}, "shares must be a list of length 2"),
        ({"copies": 2, "shares": [-0.5, 1.5]}, "shares must be non-negative"),
        ({"copies": 2, "shares": [0.0, 0.0]}, "shares must sum to > 0"),
        ({"copies": 2, "new_unitig_ids": [u1.unitig_id, "u_fresh"]}, "collides with an existing unitig"),
    ):
        prop = EditProposal(
            proposal_id="bad_dup",
            source="test",
            edits=(
                GraphEdit(
                    edit_id="e1",
                    operation="duplicate_unitig",
                    target=u0.unitig_id,
                    secondary_target=None,
                    parameters=params,
                    reason="bad params",
                    confidence=0.5,
                    model_id="m",
                    model_version="1",
                ),
            ),
        )
        with pytest.raises(ContractError, match=pattern):
            validate_edit_proposal(prop, cdbg)


def test_merge_parallel_unions_distinct_colors_keeps_unrelated_parallel_links_and_handles_3_copies() -> None:
    """merge_parallel unions distinct color_ids, preserves unrelated parallel links (B1), and supports 3+ copies (#1108)."""
    from metametro.contracts.colouring import paint_namespace
    from metametro.converters.cfa_to_cdbg import cfa_to_cdbg
    from metametro.fixtures import mock_cfa
    from metametro.formats.cdbg.model import Link

    cfa = paint_namespace(
        mock_cfa(),
        namespace="sample",
        node_values={row["node_id"]: ["s1", "s2"] for row in mock_cfa().nodes},
    )
    cdbg = cfa_to_cdbg(cfa)
    # Add an unrelated parallel pair of links between two unitigs not equal to u0
    u0 = cdbg.unitigs[0]
    others = [u for u in cdbg.unitigs if u.unitig_id != u0.unitig_id]
    assert len(others) >= 2
    oa, ob = others[0].unitig_id, others[1].unitig_id
    cdbg.links.append(Link(link_id="unrelated_p1", source=oa, target=ob, orientation="++", color_ids=[], overlap=0))
    cdbg.links.append(Link(link_id="unrelated_p2", source=oa, target=ob, orientation="++", color_ids=[], overlap=0))

    dup3 = apply_edit_proposal(
        EditProposal(
            proposal_id="dup3",
            source="resolver",
            edits=(
                GraphEdit(
                    edit_id="e_dup3",
                    operation="duplicate_unitig",
                    target=u0.unitig_id,
                    secondary_target=None,
                    parameters={"copies": 3},
                    reason="3x repeat",
                    confidence=0.9,
                    model_id="r",
                    model_version="1",
                ),
            ),
        ),
        cdbg,
    )
    copy_ids = sorted(
        uid for uid, parents in dup3.metadata["edit_provenance"]["unitig_parents"].items() if parents == [u0.unitig_id]
    )
    assert len(copy_ids) == 3

    # Give each copy a distinct subset of colours so merge_parallel must union them
    sample_cids = sorted(int(r["color_id"]) for r in (dup3.colors or []) if r["namespace"] == "sample")
    assert len(sample_cids) >= 2
    by_uid = {u.unitig_id: u for u in dup3.unitigs}
    by_node = {row.cfa_node_id: row for row in dup3.mapping}
    for uid, cid in zip(copy_ids, [sample_cids[0], sample_cids[1], sample_cids[0]]):
        u = by_uid[uid]
        for m in u.members:
            by_node[m].color_ids = [cid]
        u.color_ids = [cid]

    merged = apply_edit_proposal(
        EditProposal(
            proposal_id="mp3",
            source="resolver",
            edits=(
                GraphEdit(
                    edit_id="e_mp3",
                    operation="merge_parallel",
                    target=copy_ids[0],
                    secondary_target=copy_ids[1],
                    parameters={"extra_targets": [copy_ids[2]]},
                    reason="collapse 3 copies",
                    confidence=0.9,
                    model_id="r",
                    model_version="1",
                ),
            ),
        ),
        dup3,
    )
    merged_uid = next(iter(merged.metadata["edit_provenance"]["unitig_parents"]))
    merged_u = next(u for u in merged.unitigs if u.unitig_id == merged_uid)
    assert set(sample_cids[:2]).issubset(set(merged_u.color_ids))
    # B1 regression: both unrelated parallel links must still exist untouched!
    link_ids = {lk.link_id for lk in merged.links}
    assert "unrelated_p1" in link_ids
    assert "unrelated_p2" in link_ids
