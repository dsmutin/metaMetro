"""Colour weights of CFA and CDBG graphs (#1355).

A weight says how strongly a colour applies to one node or edge, as a number
in [0, 1]. Weights live in the optional file ``color_weights.tsv`` with columns
``target_type`` (``node`` or ``edge``), ``target_id``, ``color_id``, ``weight``.
In a CDBG, ``node`` targets are CFA node ids from ``mapping.tsv`` and ``edge``
targets are CFA edge ids (internal edges and links), so the file is the same
in both formats.

A Kraken2 weight is the share of the sequence's hitlist k-mers counted for
that taxid, unclassified k-mers (taxid 0) included in the total.
"""

from __future__ import annotations

import math
from pathlib import Path
from typing import Any

from metametro.formats.cfa.validator import parse_color_set
from metametro.tables import read_tsv, write_tsv

WEIGHTS_FILE = "color_weights.tsv"
WEIGHTS_HEADER = ["target_type", "target_id", "color_id", "weight"]


def load_color_weights(root: Path) -> list[dict[str, str]] | None:
    path = root / WEIGHTS_FILE
    if not path.is_file():
        return None
    return read_tsv(path)[1]


def dump_color_weights(graph: Any, root: Path) -> None:
    rows = getattr(graph, "color_weights", None)
    path = root / WEIGHTS_FILE
    if rows is None:
        if path.is_file():
            path.unlink()
        return
    write_tsv(path, WEIGHTS_HEADER, rows)


def copy_color_weights(source: Any, target: Any) -> None:
    rows = getattr(source, "color_weights", None)
    target.color_weights = None if rows is None else [dict(row) for row in rows]


def _targets(graph: Any, kind: str) -> dict[tuple[str, str], set[int]]:
    found: dict[tuple[str, str], set[int]] = {}
    if kind == "cfa":
        for row in graph.nodes:
            found[("node", row["node_id"])] = set(parse_color_set(row.get("color_set", row.get("colors", ""))))
        for row in graph.edges:
            found[("edge", row["edge_id"])] = set(parse_color_set(row.get("color_set", row.get("colors", ""))))
        return found
    for row in graph.mapping:
        found[("node", row.cfa_node_id)] = set(row.color_ids)
    for unitig in graph.unitigs:
        for index, edge_id in enumerate(unitig.internal_edge_ids):
            colors = unitig.internal_edge_colors[index] if index < len(unitig.internal_edge_colors) else []
            found[("edge", edge_id)] = set(colors)
    for link in graph.links:
        found[("edge", link.link_id)] = set(link.color_ids)
    return found


def color_weight_errors(graph: Any, *, kind: str) -> list[str]:
    """Collect problems in ``color_weights``. ``kind`` is ``cfa`` or ``cdbg``."""
    rows = getattr(graph, "color_weights", None)
    if rows is None:
        return []
    targets = _targets(graph, kind)
    errors: list[str] = []
    seen: set[tuple[str, str, int]] = set()
    for number, row in enumerate(rows, start=2):
        where = f"{WEIGHTS_FILE} line {number}"
        target_type = str(row.get("target_type", "")).strip()
        target_id = str(row.get("target_id", "")).strip()
        color_text = str(row.get("color_id", "")).strip()
        weight_text = str(row.get("weight", "")).strip()
        if target_type not in {"node", "edge"}:
            errors.append(f"{where}: target_type must be node or edge, got {target_type!r}")
            continue
        if (target_type, target_id) not in targets:
            errors.append(f"{where}: unknown {target_type} {target_id!r}")
            continue
        if not color_text.isdigit():
            errors.append(f"{where}: color_id must be an integer, got {color_text!r}")
            continue
        color_id = int(color_text)
        if color_id not in targets[(target_type, target_id)]:
            errors.append(f"{where}: colour {color_id} is not on {target_type} {target_id}")
            continue
        try:
            weight = float(weight_text)
        except ValueError:
            errors.append(f"{where}: weight must be a number, got {weight_text!r}")
            continue
        if not math.isfinite(weight) or weight < 0.0 or weight > 1.0:
            errors.append(f"{where}: weight must be in [0, 1], got {weight_text!r}")
            continue
        key = (target_type, target_id, color_id)
        if key in seen:
            errors.append(f"{where}: weight for {target_type} {target_id} colour {color_id} is given twice")
        seen.add(key)
    return errors


def drop_weights_outside_colours(graph: Any, *, kind: str) -> None:
    """Drop weights whose colour is no longer on their target or in the palette."""
    rows = getattr(graph, "color_weights", None)
    if rows is None:
        return
    targets = _targets(graph, kind)
    kept = []
    for row in rows:
        key = (str(row.get("target_type", "")).strip(), str(row.get("target_id", "")).strip())
        color_text = str(row.get("color_id", "")).strip()
        if color_text.isdigit() and int(color_text) in targets.get(key, set()):
            kept.append(row)
    graph.color_weights = kept


def format_weight(value: float) -> str:
    return f"{value:.6g}"
