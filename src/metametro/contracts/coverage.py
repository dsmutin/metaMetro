"""Colour CFA nodes by numeric node coverage intervals.

Coverage is binned deterministically by quantiles into contiguous bins
``bin_0 .. bin_{m-1}`` (default ``n_bins=4``) under the ``coverage`` namespace.
Node/edge ids, sequences, and topology are never modified.
"""

from __future__ import annotations

import math

import numpy as np

from metametro.contracts.colouring import paint_namespace
from metametro.errors import ContractError
from metametro.formats.cfa.model import CfaGraph


def _parse_coverage(raw: object) -> float | None:
    if raw is None:
        return None
    text = str(raw).strip()
    if not text:
        return None
    try:
        value = float(text)
    except ValueError:
        return None
    return value if math.isfinite(value) else None


def has_node_coverage(cfa: CfaGraph) -> bool:
    """Return True when at least one CFA node carries a finite numeric ``coverage``."""
    return any(_parse_coverage(row.get("coverage")) is not None for row in cfa.nodes)


def colour_by_coverage(
    cfa: CfaGraph,
    *,
    n_bins: int = 4,
    operation: str = "merge",
    namespace: str = "coverage",
) -> CfaGraph:
    """Colour CFA nodes by quantile bins of their numeric ``coverage`` column.

    Bins are always numbered contiguously ``bin_0 .. bin_{m-1}`` (default
    ``n_bins=4``). Edges inherit a bin when both endpoints fall in the same bin.
    """
    if isinstance(n_bins, bool) or not isinstance(n_bins, int) or n_bins < 1:
        raise ContractError([f"coverage n_bins must be an integer >= 1, got {n_bins!r}"])
    parsed: dict[str, float] = {}
    for row in cfa.nodes:
        val = _parse_coverage(row.get("coverage"))
        if val is not None:
            parsed[row["node_id"]] = val
    if not parsed:
        raise ContractError(["colour_by_coverage requires at least one node with numeric coverage"])

    values = np.array(list(parsed.values()), dtype=np.float64)
    if n_bins == 1 or float(values.min()) == float(values.max()):
        node_bins = {node_id: "bin_0" for node_id in parsed}
    else:
        raw_edges = np.quantile(values, np.linspace(0.0, 1.0, n_bins + 1))
        cuts = sorted({float(edge) for edge in raw_edges[1:-1]})
        raw_idx = {node_id: int(np.searchsorted(cuts, value, side="right")) for node_id, value in parsed.items()}
        remap = {old: dense for dense, old in enumerate(sorted(set(raw_idx.values())))}
        node_bins = {node_id: f"bin_{remap[idx]}" for node_id, idx in raw_idx.items()}

    node_values = {row["node_id"]: ([node_bins[row["node_id"]]] if row["node_id"] in node_bins else []) for row in cfa.nodes}
    edge_values: dict[str, list[str]] = {}
    for row in cfa.edges:
        left = node_bins.get(row["source"])
        right = node_bins.get(row["target"])
        edge_values[row["edge_id"]] = [left] if (left is not None and left == right) else []

    return paint_namespace(
        cfa,
        namespace=namespace,
        node_values=node_values,
        edge_values=edge_values,
        operation=operation,
    )
