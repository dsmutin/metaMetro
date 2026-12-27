"""Universal permutation feature importance for graph colourings (#198).

Computes colour-level and namespace-level permutation importance separately for
node errors and edge errors produced by any method evaluated on a MetaMetro
benchmark. Truth tables live strictly under ``ground_truth/`` (or
``scoring_truth/`` when ``gold.sha256`` seals ``ground_truth/``) and are never
written into ``cfa/``, ``cdbg/``, or ``cgt/``.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import shutil
import subprocess
import tempfile
from typing import Mapping, Sequence

import numpy as np

from metametro.bench.ground_truth import load_bench_gold, load_bench_gold_all
from metametro.bench.leakage import GOLD_NAMESPACES, assert_no_target_leak
from metametro.bench.select import load_bench_cdbg, load_bench_cfa
from metametro.errors import ContractError
from metametro.formats.cgt.predictions import GraphPrediction
from metametro.tables import read_tsv, write_tsv

DEFAULT_EXCLUDED_NAMESPACES: tuple[str, ...] = ("accession", "read_accession")
SENTINEL_LABELS: frozenset[str] = frozenset(
    {"", "unclassified", "unlabelled", "unlabeled", "unknown", "none", "na"}
)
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


def _is_sentinel(label: str) -> bool:
    return str(label).strip().lower() in SENTINEL_LABELS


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


def _bench_gold_namespaces(root: Path) -> set[str]:
    """Return every gold namespace declared in ``ground_truth/`` plus global defaults."""
    namespaces = set(GOLD_NAMESPACES)
    if (root / "ground_truth").is_dir():
        try:
            all_gold = load_bench_gold_all(root)
            namespaces.update(all_gold.keys())
        except Exception:
            pass
    return namespaces


def _unitig_alias_map(root: Path, cdbg) -> dict[str, str]:
    """Map unitig_id, CFA member ids (``n*``), and original contig ids (``k21_*``) to ``unitig_id``."""
    alias: dict[str, str] = {}
    member_to_unitig: dict[str, str] = {}
    for u in cdbg.unitigs:
        alias[str(u.unitig_id)] = str(u.unitig_id)
        for m in u.members:
            ms = str(m)
            alias.setdefault(ms, str(u.unitig_id))
            member_to_unitig.setdefault(ms, str(u.unitig_id))
    if (root / "cfa").is_dir():
        try:
            cfa = load_bench_cfa(root)
            for node in cfa.nodes:
                nid = str(node.node_id)
                uid = member_to_unitig.get(nid)
                if uid is None:
                    continue
                alias.setdefault(nid, uid)
                for key in ("orig_id", "contig_id", "source_id", "fastg_id", "name"):
                    val = node.features.get(key)
                    if val is not None and str(val).strip():
                        alias.setdefault(str(val).strip(), uid)
        except Exception:
            pass
    return alias


def _read_fasta_records(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    cur_id: str | None = None
    chunks: list[str] = []
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if cur_id is not None:
                records.append((cur_id, "".join(chunks).upper()))
            cur_id = line[1:].split()[0]
            chunks = []
        else:
            chunks.append(line)
    if cur_id is not None:
        records.append((cur_id, "".join(chunks).upper()))
    return records


def _revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def map_contigs_to_genomes(
    unitigs_fna: Path, genome_fastas: Sequence[Path]
) -> dict[str, str]:
    """Map each contig/unitig in ``unitigs_fna`` to its best-matching genome stem.

    Uses ``minimap2`` when on ``PATH`` (matching ``ncbi_pipeline._contig_species``),
    falling back to exact/substring k-mer matching for small synthetic benches.
    """
    if not unitigs_fna.is_file() or not genome_fastas:
        return {}
    minimap = shutil.which("minimap2")
    if minimap:
        with tempfile.TemporaryDirectory() as td:
            ref = Path(td) / "ref.fna"
            parts: list[str] = []
            for gf in sorted(genome_fastas):
                seq = "".join(s for _, s in _read_fasta_records(gf))
                if seq:
                    parts.append(f">{gf.stem}\n{seq}\n")
            ref.write_text("".join(parts), encoding="utf-8")
            proc = subprocess.run(
                [minimap, "-x", "asm20", str(ref), str(unitigs_fna)],
                capture_output=True,
                text=True,
            )
            if proc.returncode == 0 and proc.stdout.strip():
                best: dict[str, tuple[int, str]] = {}
                for line in proc.stdout.splitlines():
                    cols = line.split("\t")
                    if len(cols) < 12:
                        continue
                    q, matches, t = cols[0], int(cols[9]), cols[5]
                    prev = best.get(q)
                    if prev is None or matches > prev[0]:
                        best[q] = (matches, t)
                if best:
                    return {q: t for q, (_, t) in best.items()}

    # Deterministic substring / 15-mer fallback for small synthetic benches without minimap2 hits.
    ref_seqs = [(gf.stem, "".join(s for _, s in _read_fasta_records(gf))) for gf in sorted(genome_fastas)]
    mapped: dict[str, str] = {}
    for qid, qseq in _read_fasta_records(unitigs_fna):
        if not qseq:
            continue
        rc = _revcomp(qseq)
        k = min(15, len(qseq))
        q_kmers = {qseq[i : i + k] for i in range(0, max(1, len(qseq) - k + 1), max(1, k // 2))}
        rc_kmers = {rc[i : i + k] for i in range(0, max(1, len(rc) - k + 1), max(1, k // 2))}
        best_stem = ""
        best_score = 0
        for stem, rseq in ref_seqs:
            if qseq in rseq or rc in rseq:
                best_stem = stem
                best_score = len(qseq) + 1
                break
            score = sum(1 for km in q_kmers if km in rseq) + sum(1 for km in rc_kmers if km in rseq)
            if score > best_score:
                best_score = score
                best_stem = stem
        if best_stem and best_score > 0:
            mapped[qid] = best_stem
    return mapped


def write_node_truth(outdir: Path, node_truth: Mapping[str, str], *, truth_dir: Path | None = None) -> Path:
    """Write ``node_truth.tsv`` with columns ``node_id``, ``truth_label``."""
    target_dir = _default_truth_dir(outdir, truth_dir)
    target_dir.mkdir(parents=True, exist_ok=True)
    path = target_dir / NODE_TRUTH_FILE
    rows = [
        {"node_id": str(nid), "truth_label": str(label)}
        for nid, label in sorted(node_truth.items())
        if not _is_sentinel(str(label))
    ]
    write_tsv(path, ["node_id", "truth_label"], rows)
    return path


def write_edge_truth(outdir: Path, edge_truth: Mapping[str, int | bool], *, truth_dir: Path | None = None) -> Path:
    """Write ``edge_truth.tsv`` with columns ``edge_id``, ``same_truth``."""
    target_dir = _default_truth_dir(outdir, truth_dir)
    target_dir.mkdir(parents=True, exist_ok=True)
    path = target_dir / EDGE_TRUTH_FILE
    rows = [
        {"edge_id": str(eid), "same_truth": "1" if int(bool(val)) else "0"}
        for eid, val in sorted(edge_truth.items())
    ]
    write_tsv(path, ["edge_id", "same_truth"], rows)
    return path


def load_node_truth(outdir: Path, *, truth_dir: Path | None = None) -> dict[str, str]:
    """Read ``node_truth.tsv`` (filtering sentinel labels) or raise ``ContractError`` when absent."""
    path = _resolve_truth_file(outdir, NODE_TRUTH_FILE, truth_dir)
    if not path.is_file():
        raise ContractError([f"missing node truth file: {path}"])
    _, rows = read_tsv(path)
    truth = {
        str(r["node_id"]): str(r["truth_label"]).strip()
        for r in rows
        if not _is_sentinel(str(r.get("truth_label", "")))
    }
    if not truth:
        raise ContractError([f"empty node truth file: {path}"])
    return truth


def load_edge_truth(outdir: Path, *, truth_dir: Path | None = None) -> dict[str, int]:
    """Read ``edge_truth.tsv`` or raise ``ContractError`` when absent."""
    path = _resolve_truth_file(outdir, EDGE_TRUTH_FILE, truth_dir)
    if not path.is_file():
        raise ContractError([f"missing edge truth file: {path}"])
    _, rows = read_tsv(path)
    if not rows:
        raise ContractError([f"empty edge truth file: {path}"])
    return {str(r["edge_id"]): int(str(r["same_truth"]).strip()) for r in rows}


def build_bench_truth_tables(
    outdir: Path, *, gold_namespace: str | None = None, truth_dir: Path | None = None
) -> tuple[Path, Path]:
    """Derive ``node_truth.tsv`` and ``edge_truth.tsv`` for any MetaMetro bench.

    Supports:
    - Standard benches with ``ground_truth/<namespace>_nodes.tsv`` (including
      ``taxon``, ``genome``, etc.), mapping CFA member IDs and original contig
      IDs to CDBG ``unitig_id`` and filtering sentinel labels
      (``unclassified``, ``unlabelled``, ``unknown``).
    - Read-only benches without node-gold (e.g. ``synthetic_reads_2``,
      ``bubble_reads_2``) by mapping ``cdbg/unitigs.fna`` against ``genomes/*.fna``.
    """
    root = Path(outdir)
    cdbg = load_bench_cdbg(root)
    alias = _unitig_alias_map(root, cdbg)

    unitig_label_sets: dict[str, set[str]] = {u.unitig_id: set() for u in cdbg.unitigs}

    gold_nodes: dict[str, tuple[str, ...]] = {}
    if gold_namespace is not None:
        gold_nodes = load_bench_gold(root, namespace=gold_namespace).nodes
    elif (root / "ground_truth").is_dir():
        all_gold = load_bench_gold_all(root)
        if all_gold:
            chosen_ns = "taxon" if "taxon" in all_gold else sorted(all_gold)[0]
            gold_nodes = all_gold[chosen_ns].nodes

    if gold_nodes:
        for raw_id, raw_vals in gold_nodes.items():
            uid = alias.get(str(raw_id))
            if uid is None:
                continue
            vals = raw_vals if isinstance(raw_vals, (list, tuple, set)) else (raw_vals,)
            for v in vals:
                sv = str(v).strip()
                if not _is_sentinel(sv):
                    unitig_label_sets[uid].add(sv)
    else:
        genome_fastas = sorted((root / "genomes").glob("*.fna")) if (root / "genomes").is_dir() else []
        unitigs_fna = root / "cdbg" / "unitigs.fna"
        if genome_fastas and unitigs_fna.is_file():
            mapped = map_contigs_to_genomes(unitigs_fna, genome_fastas)
            for raw_id, genome_label in mapped.items():
                uid = alias.get(str(raw_id), str(raw_id))
                if uid in unitig_label_sets and not _is_sentinel(genome_label):
                    unitig_label_sets[uid].add(genome_label)

    node_truth: dict[str, str] = {
        uid: ",".join(sorted(labels))
        for uid, labels in unitig_label_sets.items()
        if labels
    }
    if not node_truth:
        raise ContractError([f"no labelled gold truth found in {root / 'ground_truth'}"])

    edge_truth: dict[str, int] = {}
    for link in cdbg.links:
        src_labels = unitig_label_sets.get(link.source, set())
        dst_labels = unitig_label_sets.get(link.target, set())
        if not src_labels or not dst_labels:
            continue
        edge_truth[link.link_id] = 1 if bool(src_labels & dst_labels) else 0

    return (
        write_node_truth(root, node_truth, truth_dir=truth_dir),
        write_edge_truth(root, edge_truth, truth_dir=truth_dir),
    )


def _infer_class_names(root: Path, node_truth: Mapping[str, str]) -> list[str]:
    """Infer canonical class names when ``GraphPrediction`` omits ``node_class_names``."""
    if (root / "ground_truth").is_dir():
        try:
            all_gold = load_bench_gold_all(root)
            if all_gold:
                chosen = "taxon" if "taxon" in all_gold else sorted(all_gold)[0]
                vals = [str(v) for v in all_gold[chosen].values if not _is_sentinel(str(v))]
                if vals:
                    return sorted(vals)
        except Exception:
            pass
    return sorted({v for v in node_truth.values() if not _is_sentinel(v)})


def _normalize_predictions(
    predictions: Sequence[GraphPrediction] | Mapping[str, str | int],
    *,
    class_names: Sequence[str] | None = None,
    alias: Mapping[str, str] | None = None,
    fallback_classes: Sequence[str] | None = None,
) -> dict[str, str]:
    names = list(class_names) if class_names is not None else (list(fallback_classes) if fallback_classes else None)
    if isinstance(predictions, Mapping):
        out: dict[str, str] = {}
        for k, v in predictions.items():
            key = alias.get(str(k), str(k)) if alias else str(k)
            out[key] = str(v)
        return out
    out = {}
    for item in predictions:
        if not isinstance(item, GraphPrediction):
            raise ContractError([f"expected GraphPrediction, got {type(item).__name__}"])
        key = alias.get(str(item.source_id), str(item.source_id)) if alias else str(item.source_id)
        if names is not None and 0 <= item.predicted_class < len(names):
            out[key] = str(names[item.predicted_class])
        else:
            out[key] = str(item.predicted_class)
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

    Excludes every bench-specific gold namespace discovered in ``ground_truth/``
    (in addition to ``GOLD_NAMESPACES`` and ``exclude_namespaces``). Filters out
    sentinel labels (``unclassified``, ``unlabelled``), maps CFA/MEGAHIT contig
    IDs to CDBG ``unitig_id``, and infers class names when ``GraphPrediction``
    items omit ``node_class_names``.
    """
    if node_predictions is None and edge_predictions is None:
        raise ContractError(["provide at least one of node_predictions or edge_predictions"])
    if n_repeats < 1:
        raise ContractError(["n_repeats must be >= 1"])

    root = Path(outdir)
    bench_gold = _bench_gold_namespaces(root)
    if (root / "cfa").is_dir():
        assert_no_target_leak(load_bench_cfa(root), gold_namespaces=bench_gold)
    cdbg = load_bench_cdbg(root)
    alias = _unitig_alias_map(root, cdbg)

    excluded = tuple(sorted(set(exclude_namespaces) | bench_gold))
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
        inferred = _infer_class_names(root, node_truth) if node_class_names is None else None
        pred_map = _normalize_predictions(
            node_predictions,
            class_names=node_class_names,
            alias=alias,
            fallback_classes=inferred,
        )
        matched = [
            u
            for u in cdbg.unitigs
            if u.unitig_id in node_truth
            and not _is_sentinel(node_truth[u.unitig_id])
            and u.unitig_id in pred_map
        ]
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
