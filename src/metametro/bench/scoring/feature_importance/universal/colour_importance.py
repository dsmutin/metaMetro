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
import yaml

from metametro.bench.ground_truth import load_bench_gold, load_bench_gold_all
from metametro.bench.leakage import GOLD_NAMESPACES, assert_no_target_leak
from metametro.bench.select import load_bench_cdbg, load_bench_cfa, load_bench_cgt_with_labels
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
    node_error_rate: float = 0.0
    edge_error_rate: float = 0.0


def _clean_label(label: str) -> str:
    """Remove sentinel tokens from a single or comma-joined label."""
    tokens = [tok.strip() for tok in str(label).split(",")]
    kept = [tok for tok in tokens if tok and tok.lower() not in SENTINEL_LABELS]
    return ",".join(kept)


def _is_sentinel(label: str) -> bool:
    return not _clean_label(label)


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
    """Return every gold namespace declared in ``manifest.yaml`` and ``ground_truth/`` plus global defaults.

    Propagates digest/contract verification errors from ``load_bench_gold_all``
    instead of silently falling back to global defaults.
    """
    namespaces = set(GOLD_NAMESPACES)
    manifest_path = root / "manifest.yaml"
    if manifest_path.is_file():
        manifest = yaml.safe_load(manifest_path.read_text(encoding="utf-8")) or {}
        if isinstance(manifest, dict):
            for key in ("gold_namespaces", "bench_gold_namespaces"):
                raw = manifest.get(key)
                if isinstance(raw, (list, tuple, set)):
                    namespaces.update(str(ns).strip() for ns in raw if str(ns).strip())
    if (root / "ground_truth").is_dir():
        all_gold = load_bench_gold_all(root)
        namespaces.update(all_gold.keys())
    return namespaces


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


def _unitig_alias_map(root: Path, cdbg) -> dict[str, str]:
    """Map unitig_id, CFA member ids (``n*``), and assembler contig ids (``k21_*``) to ``unitig_id``."""
    alias: dict[str, str] = {}
    member_to_unitig: dict[str, str] = {}
    for u in cdbg.unitigs:
        uid = str(u.unitig_id)
        alias[uid] = uid
        for m in u.members:
            ms = str(m)
            alias.setdefault(ms, uid)
            member_to_unitig.setdefault(ms, uid)

    if (root / "cfa").is_dir():
        cfa = load_bench_cfa(root)
        for node in cfa.nodes:
            if isinstance(node, Mapping):
                nid = str(node.get("node_id", "")).strip()
                feats = node
            else:
                nid = str(getattr(node, "node_id", "")).strip()
                feats = getattr(node, "features", {}) or {}
            uid = member_to_unitig.get(nid)
            if uid is None:
                continue
            alias.setdefault(nid, uid)
            for key in ("orig_id", "contig_id", "source_id", "fastg_id", "name"):
                val = feats.get(key) if isinstance(feats, Mapping) else None
                if val is not None and str(val).strip():
                    alias.setdefault(str(val).strip(), uid)

    # Map original assembler contigs (e.g. MEGAHIT work/megahit/final.contigs.fa k21_*)
    # back to unitig_id via exact canonical sequence match against cdbg/unitigs.fna.
    unitigs_fna = root / "cdbg" / "unitigs.fna"
    work_dir = root / "work"
    if unitigs_fna.is_file() and work_dir.is_dir():
        contig_files = sorted(work_dir.glob("*/final.contigs.fa")) + sorted(
            work_dir.glob("*/assembly.fasta")
        )
        if contig_files:
            fwd_to_uid: dict[str, str] = {}
            rc_to_uid: dict[str, str] = {}
            for uid, seq in _read_fasta_records(unitigs_fna):
                if seq:
                    fwd_to_uid.setdefault(seq, uid)
                    rc_to_uid.setdefault(_revcomp(seq), uid)
            for cf in contig_files:
                for cid, cseq in _read_fasta_records(cf):
                    uid = fwd_to_uid.get(cseq) or rc_to_uid.get(cseq)
                    if uid is not None:
                        alias.setdefault(cid, uid)

    return alias


def _minimap2_supports_preset(minimap: str) -> bool:
    try:
        proc = subprocess.run([minimap, "--help"], capture_output=True, text=True)
        return "-x " in (proc.stdout + proc.stderr)
    except OSError:
        return False


def map_contigs_to_genomes(
    unitigs_fna: Path, genome_fastas: Sequence[Path]
) -> dict[str, str]:
    """Map each contig/unitig in ``unitigs_fna`` to matching genome stem(s).

    When a unitig matches multiple genomes equally (e.g. shared sequences in
    bubble/read benchmarks), returns all matching genome stems sorted and
    comma-joined. Uses ``minimap2`` when on ``PATH``, falling back to exact
    substring / 15-mer matching for small synthetic benches.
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
            cmd = [minimap]
            if _minimap2_supports_preset(minimap):
                cmd.extend(["-x", "asm20"])
            cmd.extend([str(ref), str(unitigs_fna)])
            proc = subprocess.run(cmd, capture_output=True, text=True)
            if proc.returncode == 0 and proc.stdout.strip():
                best_score: dict[str, int] = {}
                best_targets: dict[str, set[str]] = {}
                for line in proc.stdout.splitlines():
                    cols = line.split("\t")
                    if len(cols) < 12:
                        continue
                    q, matches, t = cols[0], int(cols[9]), cols[5]
                    prev = best_score.get(q)
                    if prev is None or matches > prev:
                        best_score[q] = matches
                        best_targets[q] = {t}
                    elif matches == prev:
                        best_targets[q].add(t)
                if best_targets:
                    return {q: ",".join(sorted(ts)) for q, ts in best_targets.items()}

    # Deterministic substring / 15-mer fallback for small synthetic benches without minimap2 hits.
    ref_seqs = [(gf.stem, "".join(s for _, s in _read_fasta_records(gf))) for gf in sorted(genome_fastas)]
    mapped: dict[str, str] = {}
    for qid, qseq in _read_fasta_records(unitigs_fna):
        if not qseq:
            continue
        rc = _revcomp(qseq)
        exact_hits = [stem for stem, rseq in ref_seqs if qseq in rseq or rc in rseq]
        if exact_hits:
            mapped[qid] = ",".join(sorted(set(exact_hits)))
            continue
        k = min(15, len(qseq))
        q_kmers = {qseq[i : i + k] for i in range(0, max(1, len(qseq) - k + 1), max(1, k // 2))}
        rc_kmers = {rc[i : i + k] for i in range(0, max(1, len(rc) - k + 1), max(1, k // 2))}
        best_stems: list[str] = []
        best_score_val = 0
        for stem, rseq in ref_seqs:
            score = sum(1 for km in q_kmers if km in rseq) + sum(1 for km in rc_kmers if km in rseq)
            if score > best_score_val:
                best_score_val = score
                best_stems = [stem]
            elif score == best_score_val and score > 0:
                best_stems.append(stem)
        if best_stems and best_score_val > 0:
            mapped[qid] = ",".join(sorted(set(best_stems)))
    return mapped


def write_node_truth(outdir: Path, node_truth: Mapping[str, str], *, truth_dir: Path | None = None) -> Path:
    """Write ``node_truth.tsv`` with columns ``node_id``, ``truth_label`` (stripping sentinel tokens)."""
    target_dir = _default_truth_dir(outdir, truth_dir)
    target_dir.mkdir(parents=True, exist_ok=True)
    path = target_dir / NODE_TRUTH_FILE
    rows = []
    for nid, label in sorted(node_truth.items()):
        cleaned = _clean_label(str(label))
        if cleaned:
            rows.append({"node_id": str(nid), "truth_label": cleaned})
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
    """Read ``node_truth.tsv`` (stripping sentinel tokens) or raise ``ContractError`` when absent."""
    path = _resolve_truth_file(outdir, NODE_TRUTH_FILE, truth_dir)
    if not path.is_file():
        raise ContractError([f"missing node truth file: {path}"])
    _, rows = read_tsv(path)
    truth: dict[str, str] = {}
    for r in rows:
        cleaned = _clean_label(str(r.get("truth_label", "")))
        if cleaned:
            truth[str(r["node_id"])] = cleaned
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
      IDs to CDBG ``unitig_id`` and stripping sentinel tokens
      (``unclassified``, ``unlabelled``, ``unknown``).
    - Read-only benches without node-gold (e.g. ``synthetic_reads_2``,
      ``bubble_reads_2``) by mapping ``cdbg/unitigs.fna`` against ``genomes/*.fna``
      (assigning all matching genomes to shared unitigs).
    - Edges with either endpoint unlabelled are omitted from ``edge_truth.tsv``.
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
                for tok in _clean_label(str(v)).split(","):
                    if tok:
                        unitig_label_sets[uid].add(tok)
    else:
        genome_fastas = sorted((root / "genomes").glob("*.fna")) if (root / "genomes").is_dir() else []
        unitigs_fna = root / "cdbg" / "unitigs.fna"
        if genome_fastas and unitigs_fna.is_file():
            mapped = map_contigs_to_genomes(unitigs_fna, genome_fastas)
            for raw_id, genome_label in mapped.items():
                uid = alias.get(str(raw_id), str(raw_id))
                if uid in unitig_label_sets:
                    for tok in _clean_label(genome_label).split(","):
                        if tok:
                            unitig_label_sets[uid].add(tok)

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


def _infer_class_names(root: Path) -> list[str]:
    """Derive exact CGT ``node_class_names`` when ``GraphPrediction`` omits ``node_class_names``."""
    if (root / "cgt").is_dir():
        cgt = load_bench_cgt_with_labels(root)
        names = cgt.metadata.get("node_class_names")
        if isinstance(names, (list, tuple)) and names:
            return [str(n) for n in names]
    raise ContractError(
        ["node_class_names is required for GraphPrediction when CGT metadata has no node_class_names"]
    )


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
    if names is None:
        raise ContractError(["node_class_names is required for GraphPrediction predictions"])
    out = {}
    for item in predictions:
        if not isinstance(item, GraphPrediction):
            raise ContractError([f"expected GraphPrediction, got {type(item).__name__}"])
        key = alias.get(str(item.source_id), str(item.source_id)) if alias else str(item.source_id)
        if 0 <= item.predicted_class < len(names):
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

    Excludes every bench-specific gold namespace declared in ``manifest.yaml``
    or ``ground_truth/`` (in addition to ``GOLD_NAMESPACES`` and
    ``exclude_namespaces``). Strips sentinel tokens (``unclassified``,
    ``unlabelled``), maps CFA/MEGAHIT contig IDs to CDBG ``unitig_id``, and
    derives exact CGT ``node_class_names`` when ``GraphPrediction`` items omit
    ``node_class_names``.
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
    node_error_rate = 0.0
    if node_predictions is not None:
        raw_node_truth = load_node_truth(root)
        node_truth = {
            uid: cleaned
            for uid, lbl in raw_node_truth.items()
            if (cleaned := _clean_label(lbl))
        }
        inferred = (
            _infer_class_names(root)
            if (node_class_names is None and not isinstance(node_predictions, Mapping))
            else None
        )
        pred_map = _normalize_predictions(
            node_predictions,
            class_names=node_class_names,
            alias=alias,
            fallback_classes=inferred,
        )
        matched = [
            u
            for u in cdbg.unitigs
            if u.unitig_id in node_truth and u.unitig_id in pred_map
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
            y_node[i] = 0.0 if _clean_label(pred_map[u.unitig_id]) == node_truth[u.unitig_id] else 1.0
        node_error_rate = float(np.mean(y_node))
        node_by_color, node_by_ns = _ridge_permutation_importance(
            x_node, y_node, col_names, col_namespaces, n_repeats=n_repeats, seed=seed
        )

    edge_by_color: dict[str, float] = {}
    edge_by_ns: dict[str, float] = {}
    n_edges = 0
    edge_error_rate = 0.0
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
        edge_error_rate = float(np.mean(y_edge))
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
        node_error_rate=node_error_rate,
        edge_error_rate=edge_error_rate,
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
