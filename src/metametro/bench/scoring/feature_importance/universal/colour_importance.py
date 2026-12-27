"""Universal permutation feature importance for graph colourings (#198).

Computes colour-level and namespace-level permutation importance separately for
node errors and edge errors produced by any method evaluated on a MetaMetro
benchmark. Truth tables live strictly under ``ground_truth/`` and are never
written into ``cfa/``, ``cdbg/``, or ``cgt/``.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Mapping, Sequence

import numpy as np

from metametro.bench.ground_truth import load_bench_gold, load_bench_gold_all
from metametro.bench.leakage import GOLD_NAMESPACES, assert_no_target_leak
from metametro.bench.select import load_bench_cdbg, load_bench_cfa
from metametro.errors import ContractError
from metametro.formats.cgt.predictions import GraphPrediction
from metametro.tables import read_tsv, write_tsv

DEFAULT_EXCLUDED_NAMESPACES: tuple[str, ...] = ("accession", "read_accession")
NODE_TRUTH_FILE = "node_truth.tsv"
EDGE_TRUTH_FILE = "edge_truth.tsv"


@dataclass(frozen=True)
class ColourImportanceReport:
    """Permutation feature-importance summary for node and edge colourings."""

    node_by_color: dict[str, float]
    node_by_namespace: dict[str, float]
    edge_by_color: dict[str, float]
    edge_by_namespace: dict[str, float]
    excluded_namespaces: tuple[str, ...]
    n_nodes: int
    n_edges: int


def _default_truth_dir(outdir: Path, truth_dir: Path | None) -> Path:
    if truth_dir is not None:
        return Path(truth_dir)
    root = Path(outdir)
    # Do not mutate a sealed ground_truth/ directory protected by gold.sha256.
    if (root / "gold.sha256").is_file():
        return root / "scoring_truth"
    return root / "ground_truth"


def _resolve_truth_file(outdir: Path, filename: str, truth_dir: Path | None) -> Path:
    if truth_dir is not None:
        return Path(truth_dir) / filename
    root = Path(outdir)
    for sub in ("ground_truth", "scoring_truth"):
        candidate = root / sub / filename
        if candidate.is_file():
            return candidate
    return root / "ground_truth" / filename


def write_node_truth(outdir: Path, node_truth: Mapping[str, str], *, truth_dir: Path | None = None) -> Path:
    """Write ``node_truth.tsv`` with columns ``node_id``, ``truth_label``."""
    target_dir = _default_truth_dir(outdir, truth_dir)
    target_dir.mkdir(parents=True, exist_ok=True)
    path = target_dir / NODE_TRUTH_FILE
    rows = [{"node_id": str(nid), "truth_label": str(label)} for nid, label in sorted(node_truth.items())]
    write_tsv(path, ["node_id", "truth_label"], rows)
    return path


def write_edge_truth(outdir: Path, edge_truth: Mapping[str, int | bool], *, truth_dir: Path | None = None) -> Path:
    """Write ``edge_truth.tsv`` with columns ``edge_id``, ``same_truth``."""
    target_dir = _default_truth_dir(outdir, truth_dir)
    target_dir.mkdir(parents=True, exist_ok=True)
    path = target_dir / EDGE_TRUTH_FILE
    rows = [{"edge_id": str(eid), "same_truth": "1" if int(bool(val)) else "0"} for eid, val in sorted(edge_truth.items())]
    write_tsv(path, ["edge_id", "same_truth"], rows)
    return path


def load_node_truth(outdir: Path, *, truth_dir: Path | None = None) -> dict[str, str]:
    """Read ``node_truth.tsv`` or raise ``ContractError`` when absent."""
    path = _resolve_truth_file(outdir, NODE_TRUTH_FILE, truth_dir)
    if not path.is_file():
        raise ContractError([f"missing node truth file: {path}"])
    _, rows = read_tsv(path)
    if not rows:
        raise ContractError([f"empty node truth file: {path}"])
    return {str(r["node_id"]): str(r["truth_label"]) for r in rows}


def load_edge_truth(outdir: Path, *, truth_dir: Path | None = None) -> dict[str, int]:
    """Read ``edge_truth.tsv`` or raise ``ContractError`` when absent."""
    path = _resolve_truth_file(outdir, EDGE_TRUTH_FILE, truth_dir)
    if not path.is_file():
        raise ContractError([f"missing edge truth file: {path}"])
    _, rows = read_tsv(path)
    if not rows:
        raise ContractError([f"empty edge truth file: {path}"])
    return {str(r["edge_id"]): int(str(r["same_truth"]).strip()) for r in rows}


def build_bench_truth_tables(outdir: Path, *, gold_namespace: str | None = None, truth_dir: Path | None = None) -> tuple[Path, Path]:
    """Derive ``ground_truth/node_truth.tsv`` and ``ground_truth/edge_truth.tsv`` for a bench.

    For each CDBG unitig, its truth label is the sorted comma-joined gold label
    set of its CFA members. For each CDBG link, ``same_truth`` is ``1`` iff
    both incident unitigs share at least one gold label (and both are labelled),
    otherwise ``0``. Raises ``ContractError`` if ``ground_truth/`` is missing.
    """
    root = Path(outdir)
    cdbg = load_bench_cdbg(root)
    if gold_namespace is not None:
        gold_obj = load_bench_gold(root, namespace=gold_namespace)
    else:
        all_gold = load_bench_gold_all(root)
        if not all_gold:
            raise ContractError([f"no gold labels found in {root / 'ground_truth'}"])
        chosen_ns = "taxon" if "taxon" in all_gold else sorted(all_gold)[0]
        gold_obj = all_gold[chosen_ns]
    gold = gold_obj.nodes
    if not gold:
        raise ContractError([f"no gold labels found in {root / 'ground_truth'}"])

    node_truth: dict[str, str] = {}
    unitig_label_sets: dict[str, set[str]] = {}
    for unitig in cdbg.unitigs:
        labels: set[str] = set()
        for member in unitig.members:
            val = gold.get(member)
            if val:
                if isinstance(val, (list, tuple, set)):
                    labels.update(str(v) for v in val if str(v))
                else:
                    labels.add(str(val))
        unitig_label_sets[unitig.unitig_id] = labels
        node_truth[unitig.unitig_id] = ",".join(sorted(labels)) if labels else "unlabelled"

    edge_truth: dict[str, int] = {}
    for link in cdbg.links:
        src_labels = unitig_label_sets.get(link.source, set())
        dst_labels = unitig_label_sets.get(link.target, set())
        edge_truth[link.link_id] = 1 if (src_labels and dst_labels and bool(src_labels & dst_labels)) else 0

    return write_node_truth(root, node_truth, truth_dir=truth_dir), write_edge_truth(root, edge_truth, truth_dir=truth_dir)


def _normalize_predictions(
    predictions: Sequence[GraphPrediction] | Mapping[str, str | int],
    *,
    class_names: Sequence[str] | None = None,
) -> dict[str, str]:
    if isinstance(predictions, Mapping):
        return {str(k): str(v) for k, v in predictions.items()}
    out: dict[str, str] = {}
    for item in predictions:
        if not isinstance(item, GraphPrediction):
            raise ContractError([f"expected GraphPrediction, got {type(item).__name__}"])
        if class_names is not None and 0 <= item.predicted_class < len(class_names):
            out[str(item.source_id)] = str(class_names[item.predicted_class])
        else:
            out[str(item.source_id)] = str(item.predicted_class)
    return out


def _ridge_permutation_importance(
    x: np.ndarray,
    y: np.ndarray,
    col_names: list[str],
    col_namespaces: list[str],
    *,
    n_repeats: int,
    seed: int,
    alpha: float = 1e-2,
) -> tuple[dict[str, float], dict[str, float]]:
    if x.shape[0] == 0 or x.shape[1] == 0:
        return {}, {}
    n, p = x.shape
    design = np.hstack([np.ones((n, 1), dtype=np.float64), x.astype(np.float64)])
    reg = np.eye(p + 1, dtype=np.float64) * alpha
    reg[0, 0] = 0.0
    weights = np.linalg.solve(design.T @ design + reg, design.T @ y.astype(np.float64))
    base_pred = design @ weights
    base_mse = float(np.mean((y - base_pred) ** 2))

    rng = np.random.default_rng(seed)
    by_color: dict[str, float] = {}
    for j, name in enumerate(col_names):
        deltas: list[float] = []
        for _ in range(n_repeats):
            perm = design.copy()
            perm[:, j + 1] = rng.permutation(perm[:, j + 1])
            mse = float(np.mean((y - perm @ weights) ** 2))
            deltas.append(max(0.0, mse - base_mse))
        by_color[name] = float(np.mean(deltas))

    ns_groups: dict[str, list[int]] = {}
    for j, ns in enumerate(col_namespaces):
        ns_groups.setdefault(ns, []).append(j)
    by_namespace: dict[str, float] = {}
    for ns, cols in sorted(ns_groups.items()):
        deltas = []
        for _ in range(n_repeats):
            perm = design.copy()
            order = rng.permutation(n)
            for j in cols:
                perm[:, j + 1] = perm[order, j + 1]
            mse = float(np.mean((y - perm @ weights) ** 2))
            deltas.append(max(0.0, mse - base_mse))
        by_namespace[ns] = float(np.mean(deltas))
    return by_color, by_namespace


def compute_colour_feature_importance(
    outdir: Path,
    *,
    node_predictions: Sequence[GraphPrediction] | Mapping[str, str | int] | None = None,
    edge_predictions: Sequence[GraphPrediction] | Mapping[str, str | int] | None = None,
    node_class_names: Sequence[str] | None = None,
    exclude_namespaces: Sequence[str] = DEFAULT_EXCLUDED_NAMESPACES,
    n_repeats: int = 10,
    seed: int = 0,
) -> ColourImportanceReport:
    """Compute node-level and edge-level permutation importance over graph colourings.

    Excludes ``GOLD_NAMESPACES`` and ``exclude_namespaces`` (by default
    ``read_accession`` / ``accession``) from feature columns. Raises
    ``ContractError`` when truth tables are missing or predictions are empty.
    """
    if node_predictions is None and edge_predictions is None:
        raise ContractError(["provide at least one of node_predictions or edge_predictions"])
    if n_repeats < 1:
        raise ContractError(["n_repeats must be >= 1"])

    root = Path(outdir)
    if (root / "cfa").is_dir():
        assert_no_target_leak(load_bench_cfa(root))
    cdbg = load_bench_cdbg(root)

    excluded = tuple(sorted(set(exclude_namespaces) | set(GOLD_NAMESPACES)))
    excluded_set = set(excluded)

    color_info: dict[int, tuple[str, str]] = {}
    for row in cdbg.colors or []:
        cid_text = str(row.get("color_id", "")).strip()
        if not cid_text.isdigit():
            continue
        ns = str(row.get("namespace", "")).strip()
        val = str(row.get("value", row.get("name", cid_text))).strip()
        if ns in excluded_set:
            continue
        color_info[int(cid_text)] = (ns, f"{ns}:{val}")

    kept_cids = sorted(color_info)
    col_names = [color_info[c][1] for c in kept_cids]
    col_namespaces = [color_info[c][0] for c in kept_cids]
    cid_to_col = {c: idx for idx, c in enumerate(kept_cids)}

    node_by_color: dict[str, float] = {}
    node_by_ns: dict[str, float] = {}
    n_nodes = 0
    if node_predictions is not None:
        node_truth = load_node_truth(root)
        pred_map = _normalize_predictions(node_predictions, class_names=node_class_names)
        matched = [u for u in cdbg.unitigs if u.unitig_id in node_truth and u.unitig_id in pred_map]
        if not matched:
            raise ContractError(["no overlapping unitig ids between node_predictions and node_truth.tsv"])
        n_nodes = len(matched)
        x_node = np.zeros((n_nodes, len(kept_cids)), dtype=np.float64)
        y_node = np.zeros(n_nodes, dtype=np.float64)
        for i, u in enumerate(matched):
            for cid in u.color_ids:
                col = cid_to_col.get(cid)
                if col is not None:
                    x_node[i, col] = 1.0
            y_node[i] = 0.0 if pred_map[u.unitig_id] == node_truth[u.unitig_id] else 1.0
        node_by_color, node_by_ns = _ridge_permutation_importance(
            x_node, y_node, col_names, col_namespaces, n_repeats=n_repeats, seed=seed
        )

    edge_by_color: dict[str, float] = {}
    edge_by_ns: dict[str, float] = {}
    n_edges = 0
    if edge_predictions is not None:
        edge_truth = load_edge_truth(root)
        pred_map = _normalize_predictions(edge_predictions)
        matched_links = [lk for lk in cdbg.links if lk.link_id in edge_truth and lk.link_id in pred_map]
        if not matched_links:
            raise ContractError(["no overlapping link ids between edge_predictions and edge_truth.tsv"])
        n_edges = len(matched_links)
        x_edge = np.zeros((n_edges, len(kept_cids)), dtype=np.float64)
        y_edge = np.zeros(n_edges, dtype=np.float64)
        for i, lk in enumerate(matched_links):
            for cid in lk.color_ids:
                col = cid_to_col.get(cid)
                if col is not None:
                    x_edge[i, col] = 1.0
            y_edge[i] = 0.0 if str(pred_map[lk.link_id]) == str(edge_truth[lk.link_id]) else 1.0
        edge_by_color, edge_by_ns = _ridge_permutation_importance(
            x_edge, y_edge, col_names, col_namespaces, n_repeats=n_repeats, seed=seed + 1
        )

    return ColourImportanceReport(
        node_by_color=node_by_color,
        node_by_namespace=node_by_ns,
        edge_by_color=edge_by_color,
        edge_by_namespace=edge_by_ns,
        excluded_namespaces=excluded,
        n_nodes=n_nodes,
        n_edges=n_edges,
    )


def write_colour_importance(report: ColourImportanceReport, outpath: Path) -> Path:
    """Write node and edge namespace/colour importances to a TSV file."""
    path = Path(outpath)
    path.parent.mkdir(parents=True, exist_ok=True)
    rows: list[dict[str, str]] = []
    for level, mapping in (
        ("node_namespace", report.node_by_namespace),
        ("node_color", report.node_by_color),
        ("edge_namespace", report.edge_by_namespace),
        ("edge_color", report.edge_by_color),
    ):
        for key, val in sorted(mapping.items(), key=lambda kv: (-kv[1], kv[0])):
            rows.append({"level": level, "feature": key, "importance": f"{val:.6f}"})
    write_tsv(path, ["level", "feature", "importance"], rows)
    return path
