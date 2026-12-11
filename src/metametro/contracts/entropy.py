"""Colour CFA nodes by Shannon sequence entropy intervals.

Entropy is computed per node sequence (base-level for ``k=1``, k-mer level for
``k>1``) and binned deterministically by quantiles into contiguous bins
``bin_0 .. bin_{m-1}`` (default ``n_bins=4``) under the ``entropy`` namespace.
Node/edge ids, sequences, and topology are never modified.
"""

from __future__ import annotations

import math
from collections import Counter

import numpy as np

from metametro.contracts.colouring import paint_namespace
from metametro.errors import ContractError
from metametro.formats.cfa.model import CfaGraph


def sequence_entropy(sequence: str, *, k: int = 1) -> float:
    """Return Shannon entropy (bits) of ``sequence`` over k-mers (default ``k=1``)."""
    if isinstance(k, bool) or not isinstance(k, int) or k < 1:
        raise ContractError([f"entropy k must be an integer >= 1, got {k!r}"])
    text = sequence.upper()
    if len(text) < k:
        return 0.0
    if k == 1:
        counts = [text.count(base) for base in "ACGTN"]
        total = sum(counts)
        if total == 0:
            return 0.0
        value = 0.0
        for count in counts:
            if count:
                p = count / total
                value -= p * math.log2(p)
        return float(value)
    kmers = Counter(text[i : i + k] for i in range(len(text) - k + 1))
    total = sum(kmers.values())
    if total == 0:
        return 0.0
    value = 0.0
    for count in kmers.values():
        p = count / total
        value -= p * math.log2(p)
    return float(value)


def colour_by_entropy(
    cfa: CfaGraph,
    *,
    k: int = 1,
    n_bins: int = 4,
    operation: str = "merge",
    namespace: str = "entropy",
) -> CfaGraph:
    """Colour CFA nodes by quantile bins of their sequence Shannon entropy.

    Bins are always numbered contiguously ``bin_0 .. bin_{m-1}`` (default
    ``n_bins=4``). Edges inherit a bin when both endpoints fall in the same bin.
    """
    if isinstance(k, bool) or not isinstance(k, int) or k < 1:
        raise ContractError([f"entropy k must be an integer >= 1, got {k!r}"])
    if isinstance(n_bins, bool) or not isinstance(n_bins, int) or n_bins < 1:
        raise ContractError([f"entropy n_bins must be an integer >= 1, got {n_bins!r}"])
    if not cfa.nodes:
        raise ContractError(["colour_by_entropy requires at least one node"])

    scores = {row["node_id"]: sequence_entropy(cfa.sequences.get(row["node_id"], ""), k=k) for row in cfa.nodes}
    values = np.array(list(scores.values()), dtype=np.float64)
    if n_bins == 1 or float(values.min()) == float(values.max()):
        node_bins = {node_id: "bin_0" for node_id in scores}
    else:
        raw_edges = np.quantile(values, np.linspace(0.0, 1.0, n_bins + 1))
        cuts = sorted({float(edge) for edge in raw_edges[1:-1]})
        raw_idx = {node_id: int(np.searchsorted(cuts, score, side="right")) for node_id, score in scores.items()}
        remap = {old: dense for dense, old in enumerate(sorted(set(raw_idx.values())))}
        node_bins = {node_id: f"bin_{remap[idx]}" for node_id, idx in raw_idx.items()}

    node_values = {row["node_id"]: [node_bins[row["node_id"]]] for row in cfa.nodes}
    edge_values: dict[str, list[str]] = {}
    for row in cfa.edges:
        left = node_bins[row["source"]]
        right = node_bins[row["target"]]
        edge_values[row["edge_id"]] = [left] if left == right else []

    return paint_namespace(
        cfa,
        namespace=namespace,
        node_values=node_values,
        edge_values=edge_values,
        operation=operation,
    )
