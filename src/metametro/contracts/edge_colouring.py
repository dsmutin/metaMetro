"""Colour CFA edges from the colours of their incident vertices.

Implements both modes agreed for T8 (#253 / #315):
- ``average``: average the normalised vertex colour distributions of ``source``
  and ``target`` and keep every colour with average mass ``>= threshold``
  (default ``0.5``; no argmax fallback).
- ``intersection``: keep colours present on both ``source`` and ``target``.

Only non-gold layers are read; gold namespaces (``GOLD_NAMESPACES``) are never
used. Writes only ``target=("edge",)`` so vertices, ids, sequences, and
topology remain untouched.
"""

from __future__ import annotations

import math
from typing import Iterable, Sequence

from metametro.contracts.colouring import GOLD_NAMESPACES, colour_cfa
from metametro.errors import ContractError
from metametro.formats.cfa.model import CfaGraph
from metametro.formats.cfa.validator import parse_color_set

EDGE_COLOURING_MODES = ("average", "intersection")
EDGE_SOURCES = ("sample", "kraken2", "kaiju", "composition", "entropy", "coverage", "decaying")
_NEVER_EDGE_SOURCE = frozenset({"edge_average", "accession"})


def edge_colour_sources(
    cfa: CfaGraph,
    source: str | Sequence[str] | None = None,
    *,
    gold_namespaces: Iterable[str] | None = None,
) -> tuple[str, ...]:
    """Return the non-gold source namespaces read by edge colouring on ``cfa``."""
    present: list[str] = []
    for row in cfa.colors or []:
        ns = str(row.get("namespace", ""))
        if ns and ns not in present:
            present.append(ns)
    blocked_gold = set(GOLD_NAMESPACES) | set(gold_namespaces or ()) | set(cfa.metadata.get('gold_namespaces') or ())
    if source is not None:
        wanted = (source,) if isinstance(source, str) else tuple(source)
        bad = [name for name in wanted if name in blocked_gold or name in _NEVER_EDGE_SOURCE]
        if bad:
            raise ContractError([f"edge colouring cannot read gold or excluded colours: {', '.join(bad)}"])
        return tuple(name for name in wanted if name in present)
    for preferred in EDGE_SOURCES:
        if preferred in present:
            return (preferred,)
    return tuple(ns for ns in present if ns not in blocked_gold and ns not in _NEVER_EDGE_SOURCE)


def colour_edges_by_averaging(
    cfa: CfaGraph,
    *,
    source: str | Sequence[str] | None = None,
    mode: str = "average",
    threshold: float = 0.5,
    operation: str = "merge",
    namespace: str = "edge_average",
    gold_namespaces: Iterable[str] | None = None,
) -> CfaGraph:
    """Colour CFA edges from incident vertex colour distributions without altering nodes."""
    if mode not in EDGE_COLOURING_MODES:
        raise ContractError([f"unknown edge colouring mode: {mode!r}; expected one of {EDGE_COLOURING_MODES}"])
    if isinstance(threshold, bool) or not isinstance(threshold, (int, float)) or not math.isfinite(threshold) or not (0.0 < float(threshold) <= 1.0):
        raise ContractError([f"edge colouring threshold must be a finite number in (0, 1], got {threshold!r}"])
    selected_sources = set(edge_colour_sources(cfa, source, gold_namespaces=gold_namespaces))
    if not selected_sources:
        raise ContractError(["edge colouring requires at least one allowed non-gold vertex colour layer"])

    id_to_value: dict[int, str] = {}
    for row in cfa.colors or []:
        if row.get("namespace") in selected_sources:
            id_to_value[int(row["color_id"])] = f"{row['namespace']}:{row['value']}"

    node_vals: dict[str, list[str]] = {}
    for row in cfa.nodes:
        raw = row.get("color_set", row.get("colors", ""))
        vals = sorted({id_to_value[cid] for cid in parse_color_set(raw) if cid in id_to_value})
        node_vals[row["node_id"]] = vals

    edge_values: dict[str, list[str]] = {}
    for row in cfa.edges:
        u_vals = node_vals.get(row["source"], [])
        v_vals = node_vals.get(row["target"], [])
        if mode == "intersection":
            kept = sorted(set(u_vals) & set(v_vals))
        else:
            dist: dict[str, float] = {}
            if u_vals:
                w_u = 1.0 / len(u_vals)
                for val in u_vals:
                    dist[val] = dist.get(val, 0.0) + 0.5 * w_u
            if v_vals:
                w_v = 1.0 / len(v_vals)
                for val in v_vals:
                    dist[val] = dist.get(val, 0.0) + 0.5 * w_v
            kept = sorted(val for val, mass in dist.items() if mass + 1e-12 >= threshold)
        edge_values[row["edge_id"]] = kept

    # Extend color dictionary with new namespace entries, leaving existing ids intact.
    existing_colors = [dict(row) for row in (cfa.colors or [])]
    next_id = max((int(row["color_id"]) for row in existing_colors), default=0) + 1
    existing_lookup = {(row["namespace"], row["value"]): int(row["color_id"]) for row in existing_colors}
    all_new_vals = sorted({val for vals in edge_values.values() for val in vals})
    val_to_id: dict[str, int] = {}
    for val in all_new_vals:
        key = (namespace, val)
        if key in existing_lookup:
            val_to_id[val] = existing_lookup[key]
        else:
            val_to_id[val] = next_id
            existing_colors.append({"color_id": str(next_id), "namespace": namespace, "value": val})
            existing_lookup[key] = next_id
            next_id += 1

    edge_color_ids = {eid: [val_to_id[val] for val in vals] for eid, vals in edge_values.items()}
    prev_target = list(cfa.metadata.get("colour_target") or [])
    result = colour_cfa(
        cfa,
        node_colors=None,
        edge_colors=edge_color_ids,
        operation=operation,
        colors=existing_colors,
        target=("edge",),
    )
    if "node" in prev_target and "node" not in (result.metadata.get("colour_target") or []):
        result.metadata["colour_target"] = ["node", "edge"]
    return result
