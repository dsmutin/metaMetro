"""Adapter and colouring classes of node and edge colourings (#1354).

A colour namespace may declare one class:

- ``single``: at most one colour of the namespace on a node or edge.
- ``unrelated_set``: any number of colours, with no relation between them.
- ``graph_linked``: any number of colours whose relations (parent/child) are
  listed in ``color_relations.tsv``.
- ``dictionary``: colours whose values are ``key=value`` entries; a node or
  edge carries at most one value per key.

Declarations live in the optional file ``colouring_classes.tsv``
(``namespace``, ``colouring_class``). A namespace without a declaration has no
class and is not checked, so existing graphs keep loading unchanged.
``DEFAULT_NAMESPACE_CLASSES`` records the proposed mapping of the built-in
namespaces from the draft manifest; it is a proposal, not enforced.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

from metametro.formats.cfa.validator import parse_color_set
from metametro.tables import read_tsv, write_tsv

COLOURING_CLASSES = ("single", "unrelated_set", "graph_linked", "dictionary")
CLASSES_FILE = "colouring_classes.tsv"
RELATIONS_FILE = "color_relations.tsv"
CLASSES_HEADER = ["namespace", "colouring_class"]
RELATIONS_HEADER = ["namespace", "child_color_id", "parent_color_id"]

DEFAULT_NAMESPACE_CLASSES: dict[str, str] = {
    "composition": "single",
    "coverage": "single",
    "entropy": "single",
    "sample": "unrelated_set",
    "accession": "unrelated_set",
    "decaying": "unrelated_set",
    "edge_average": "unrelated_set",
    "edge_decaying": "unrelated_set",
    "kraken2": "graph_linked",
    "kaiju": "graph_linked",
    "metax": "graph_linked",
    "taxon": "graph_linked",
}


def _palette(colors: list[dict[str, str]] | None) -> dict[int, tuple[str, str]]:
    palette: dict[int, tuple[str, str]] = {}
    for row in colors or []:
        raw = str(row.get("color_id", "")).strip()
        if raw.lstrip("-").isdigit():
            palette[int(raw)] = (str(row.get("namespace", "")), str(row.get("value", row.get("name", ""))))
    return palette


def declared_classes(graph: Any) -> dict[str, str]:
    """Return ``namespace -> class`` declared on ``graph`` (empty when none)."""
    declared: dict[str, str] = {}
    for row in getattr(graph, "colouring_classes", None) or []:
        declared[str(row.get("namespace", "")).strip()] = str(row.get("colouring_class", "")).strip()
    return declared


def _targets_cfa(graph: Any) -> list[tuple[str, list[int]]]:
    targets = []
    for row in graph.nodes:
        targets.append((f"node {row.get('node_id', '')}", parse_color_set(row.get("color_set", ""))))
    for row in graph.edges:
        targets.append((f"edge {row.get('edge_id', '')}", parse_color_set(row.get("color_set", ""))))
    return targets


def _targets_cdbg(graph: Any) -> list[tuple[str, list[int]]]:
    targets = []
    for row in graph.mapping:
        targets.append((f"CFA node {row.cfa_node_id}", list(row.color_ids)))
    for unitig in graph.unitigs:
        for edge_id, colors in zip(unitig.internal_edge_ids, unitig.internal_edge_colors):
            targets.append((f"internal edge {edge_id}", list(colors)))
    for link in graph.links:
        targets.append((f"link {link.link_id}", list(link.color_ids)))
    return targets


def colouring_class_errors(graph: Any, *, kind: str) -> list[str]:
    """Collect violations of declared colouring classes. ``kind`` is ``cfa`` or ``cdbg``."""
    class_rows = getattr(graph, "colouring_classes", None)
    relation_rows = getattr(graph, "color_relations", None)
    if class_rows is None and relation_rows is None:
        return []
    errors: list[str] = []
    declared: dict[str, str] = {}
    for row in class_rows or []:
        namespace = str(row.get("namespace", "")).strip()
        klass = str(row.get("colouring_class", "")).strip()
        if not namespace:
            errors.append(f"{CLASSES_FILE}: empty namespace")
            continue
        if namespace in declared:
            errors.append(f"{CLASSES_FILE}: namespace {namespace!r} declared twice")
        if klass not in COLOURING_CLASSES:
            errors.append(f"{CLASSES_FILE}: unknown colouring class {klass!r} for {namespace!r}")
        declared[namespace] = klass

    palette = _palette(graph.colors)
    by_namespace: dict[str, set[int]] = {}
    for color_id, (namespace, _value) in palette.items():
        by_namespace.setdefault(namespace, set()).add(color_id)

    parents: dict[int, int] = {}
    related_namespaces: set[str] = set()
    for row in relation_rows or []:
        namespace = str(row.get("namespace", "")).strip()
        child_raw = str(row.get("child_color_id", "")).strip()
        parent_raw = str(row.get("parent_color_id", "")).strip()
        if not (child_raw.isdigit() and parent_raw.isdigit()):
            errors.append(f"{RELATIONS_FILE}: colour ids must be integers, got {child_raw!r} and {parent_raw!r}")
            continue
        child, parent = int(child_raw), int(parent_raw)
        related_namespaces.add(namespace)
        if declared.get(namespace) != "graph_linked":
            errors.append(f"{RELATIONS_FILE}: namespace {namespace!r} is not declared graph_linked")
        for color_id in (child, parent):
            if color_id not in by_namespace.get(namespace, set()):
                errors.append(f"{RELATIONS_FILE}: color_id {color_id} is not a colour of namespace {namespace!r}")
        if child == parent:
            errors.append(f"{RELATIONS_FILE}: color_id {child} is its own parent")
        elif child in parents and parents[child] != parent:
            errors.append(f"{RELATIONS_FILE}: color_id {child} has two parents")
        parents.setdefault(child, parent)
    for start in parents:
        seen = set()
        current = start
        while current in parents:
            if current in seen:
                errors.append(f"{RELATIONS_FILE}: cycle through color_id {start}")
                break
            seen.add(current)
            current = parents[current]

    targets = _targets_cfa(graph) if kind == "cfa" else _targets_cdbg(graph)
    for namespace, klass in declared.items():
        ids = by_namespace.get(namespace, set())
        if klass == "single":
            for label, colors in targets:
                hits = [c for c in colors if c in ids]
                if len(hits) > 1:
                    errors.append(f"{label}: namespace {namespace!r} is single but has colours {sorted(hits)}")
        elif klass == "dictionary":
            keys: dict[int, str] = {}
            for color_id in ids:
                value = palette[color_id][1]
                key, sep, _rest = value.partition("=")
                if not sep or key == "":
                    errors.append(f"namespace {namespace!r} is dictionary but colour {color_id} value {value!r} is not key=value")
                keys[color_id] = key
            for label, colors in targets:
                seen_keys: dict[str, int] = {}
                for color_id in colors:
                    if color_id not in keys:
                        continue
                    key = keys[color_id]
                    if key in seen_keys and seen_keys[key] != color_id:
                        errors.append(f"{label}: dictionary namespace {namespace!r} has two values for key {key!r}")
                    seen_keys[key] = color_id
    return errors


def parent_chain(graph: Any, color_id: int) -> list[int]:
    """Return ``color_id`` followed by its parents, nearest first."""
    parents = {}
    for row in getattr(graph, "color_relations", None) or []:
        child = str(row.get("child_color_id", "")).strip()
        parent = str(row.get("parent_color_id", "")).strip()
        if child.isdigit() and parent.isdigit():
            parents.setdefault(int(child), int(parent))
    chain = [color_id]
    while chain[-1] in parents and parents[chain[-1]] not in chain:
        chain.append(parents[chain[-1]])
    return chain


def load_colouring_classes(root: Path) -> tuple[list[dict[str, str]] | None, list[dict[str, str]] | None]:
    classes = relations = None
    if (root / CLASSES_FILE).is_file():
        _, classes = read_tsv(root / CLASSES_FILE)
    if (root / RELATIONS_FILE).is_file():
        _, relations = read_tsv(root / RELATIONS_FILE)
    return classes, relations


def dump_colouring_classes(graph: Any, root: Path) -> None:
    for name, rows, header in (
        (CLASSES_FILE, getattr(graph, "colouring_classes", None), CLASSES_HEADER),
        (RELATIONS_FILE, getattr(graph, "color_relations", None), RELATIONS_HEADER),
    ):
        path = root / name
        if rows is None:
            if path.is_file():
                path.unlink()
            continue
        write_tsv(path, header, rows)


def copy_colouring_classes(source: Any, target: Any) -> None:
    """Copy class declarations and relations between a CFA and a CDBG."""
    for attr in ("colouring_classes", "color_relations"):
        rows = getattr(source, attr, None)
        setattr(target, attr, None if rows is None else [dict(row) for row in rows])


def drop_relations_outside_palette(graph: Any) -> None:
    """Drop relations that name a colour no longer in the colour dictionary.

    Used after colours are removed (``filter_colours``, gold removal).
    """
    rows = getattr(graph, "color_relations", None)
    if rows is None:
        return
    known = set(_palette(graph.colors))
    kept = []
    for row in rows:
        child = str(row.get("child_color_id", "")).strip()
        parent = str(row.get("parent_color_id", "")).strip()
        if child.isdigit() and parent.isdigit() and int(child) in known and int(parent) in known:
            kept.append(row)
    graph.color_relations = kept
