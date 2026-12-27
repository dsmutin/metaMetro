#!/usr/bin/env python3
"""Compare cross-assembly gradients on the recorded Flye / MEGAHIT runs (#322).

Gradients per base (ONT) node, all computed by
``colour_by_evidence_assembly_with_bridges`` or from the alignment it uses:

* ``cov_frac``: ``evidence_cov_frac``, the fraction of the node covered by primary
  Illumina alignments;
* ``identity``: ``evidence_identity``, the alignment-length-weighted identity of
  the primary Illumina alignments;
* ``hit_count``: ``evidence_depth`` as written today, the number of primary
  alignment records on the node;
* ``illumina_depth``: ``evidence_depth`` as the task defines it, the
  alignment-length-weighted MEGAHIT depth (``multi=`` in ``final.contigs.fa``,
  read with ``megahit_coverage``) of the primary alignments;
* ``cov_x_identity``: ``cov_frac * identity``;
* ``cov_rank_plus_depth_rank``: the sum of the within-graph ranks of ``cov_frac``
  and ``illumina_depth`` (a two-dimensional gradient reduced to one score).

Truth comes from the pinned genomes only: minimap2 ``asm5`` of the node
sequences against ``<data>/genomes``. ``node_error`` is ``1 - identity`` over all
alignments of the node; ``misplaced`` is 1 when the node is unmapped or at least
two genomes each carry 10% or more of its aligned bases.

For each gradient the table gives Spearman correlation with ``node_error`` and,
when both classes exist, the AUC for ranking misplaced nodes above the others.

Usage (from the repository root, with minimap2 on PATH)::

    python scripts/cross_assembly_gradients.py
"""

from __future__ import annotations

import argparse
import csv
import re
import shutil
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from metametro.bench.data.universal.community import megahit_coverage  # noqa: E402
from metametro.contracts.assembly import gfa_to_cfa, load_genomes  # noqa: E402
from metametro.contracts.cross_assembly import align_evidence, colour_by_evidence_assembly_with_bridges  # noqa: E402
from metametro.errors import ContractError  # noqa: E402

DATA = ROOT / "docs" / "benchmarks" / "repeat-graph"
GRAPHS = (("graph_before_rr", "graph_before_rr.gfa"), ("assembly_graph", "assembly_graph.gfa"))
GRADIENTS = ("cov_frac", "identity", "hit_count", "illumina_depth", "cov_x_identity", "cov_rank_plus_depth_rank")
COLUMNS = (
    "ont_reads", "illumina_reads", "graph", "nodes", "misplaced_nodes", "node_error_min", "node_error_max",
    *(f"spearman_{g}" for g in GRADIENTS), *(f"auc_misplaced_{g}" for g in GRADIENTS),
)
NODE_COLUMNS = (
    "ont_reads", "illumina_reads", "graph", "node_id", "length", "node_error", "misplaced", *GRADIENTS,
)


def _paf(preset: str, target: Path, query: Path) -> list[list[str]]:
    binary = shutil.which("minimap2")
    if binary is None:
        raise ContractError(["minimap2 executable not found on PATH"])
    done = subprocess.run([binary, "-x", preset, "-c", "--secondary=yes", str(target), str(query)],
                          capture_output=True, text=True, check=False)
    if done.returncode != 0:
        raise ContractError([f"minimap2 failed (exit {done.returncode}): {done.stderr.strip()}"])
    return [line.split("\t") for line in done.stdout.splitlines() if line.strip()]


def _union(intervals: list[tuple[int, int]]) -> int:
    total = 0
    start = end = None
    for a, b in sorted(intervals):
        if start is None:
            start, end = a, b
        elif a <= end:
            end = max(end, b)
        else:
            total += end - start
            start, end = a, b
    return total + (end - start if start is not None else 0)


def node_truth(cfa, genomes_fa: Path, work: Path, tag: str) -> dict[str, tuple[float, int]]:
    fasta = work / f"{tag}.fa"
    fasta.write_text("".join(f">{n}\n{s}\n" for n, s in sorted(cfa.sequences.items())), encoding="utf-8")
    match: dict[str, int] = defaultdict(int)
    block: dict[str, int] = defaultdict(int)
    per_genome: dict[str, dict[str, list[tuple[int, int]]]] = defaultdict(lambda: defaultdict(list))
    for row in _paf("asm5", genomes_fa, fasta):
        match[row[0]] += int(row[9])
        block[row[0]] += int(row[10])
        per_genome[row[0]][row[5]].append((int(row[2]), int(row[3])))
    truth = {}
    for node in cfa.sequences:
        error = 1.0 - match[node] / block[node] if block[node] else 1.0
        bases = {g: _union(ivs) for g, ivs in per_genome.get(node, {}).items()}
        total = sum(bases.values())
        misplaced = int(not total or sum(1 for b in bases.values() if b >= 0.10 * total) >= 2)
        truth[node] = (error, misplaced)
    return truth


def _ranks(values: list[float]) -> list[float]:
    order = sorted(range(len(values)), key=lambda i: values[i])
    ranks = [0.0] * len(values)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and values[order[j + 1]] == values[order[i]]:
            j += 1
        for k in range(i, j + 1):
            ranks[order[k]] = (i + j) / 2 + 1
        i = j + 1
    return ranks


def spearman(x: list[float], y: list[float]) -> float | None:
    if len(x) < 3:
        return None
    rx, ry = _ranks(x), _ranks(y)
    mx, my = sum(rx) / len(rx), sum(ry) / len(ry)
    sxy = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    sxx = sum((a - mx) ** 2 for a in rx)
    syy = sum((b - my) ** 2 for b in ry)
    if sxx == 0 or syy == 0:
        return None
    return sxy / (sxx * syy) ** 0.5


def auc(scores: list[float], labels: list[int]) -> float | None:
    pos = [s for s, l in zip(scores, labels) if l]
    neg = [s for s, l in zip(scores, labels) if not l]
    if not pos or not neg:
        return None
    wins = sum((p > n) + 0.5 * (p == n) for p in pos for n in neg)
    return wins / (len(pos) * len(neg))


def _fmt(value: float | None) -> str:
    return "NA" if value is None else f"{value:.4f}"


def contig_depths(contigs: Path) -> dict[str, float]:
    depths = {}
    for line in contigs.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            depth = megahit_coverage(line[1:])
            depths[name] = float(depth) if depth is not None else 0.0
    return depths


def gradients(cfa, contigs: Path, work: Path) -> dict[str, dict[str, float]]:
    alignment = align_evidence(cfa, contigs, backend="minimap2", work_dir=work)
    coloured, _ = colour_by_evidence_assembly_with_bridges(cfa, alignment=alignment)
    depths = contig_depths(contigs)
    weighted: dict[str, float] = defaultdict(float)
    weight: dict[str, float] = defaultdict(float)
    for rec in alignment.records:
        if rec.is_primary:
            w = max(1, rec.tend - rec.tstart)
            weighted[rec.node_id] += depths.get(rec.evidence_id, 0.0) * w
            weight[rec.node_id] += w
    out: dict[str, dict[str, float]] = {}
    for row in coloured.nodes:
        nid = str(row["node_id"])
        cov = float(row["evidence_cov_frac"])
        ident = float(row["evidence_identity"])
        out[nid] = {
            "cov_frac": cov,
            "identity": ident,
            "hit_count": float(row["evidence_depth"]),
            "illumina_depth": weighted[nid] / weight[nid] if weight[nid] else 0.0,
            "cov_x_identity": cov * ident,
        }
    ids = sorted(out)
    rc = _ranks([out[n]["cov_frac"] for n in ids])
    rd = _ranks([out[n]["illumina_depth"] for n in ids])
    for n, a, b in zip(ids, rc, rd):
        out[n]["cov_rank_plus_depth_rank"] = a + b
    return out


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--data", type=Path, default=DATA)
    parser.add_argument("--output", type=Path, default=DATA.parent / "cross-assembly-gradients.tsv")
    parser.add_argument("--nodes-output", type=Path, default=None)
    args = parser.parse_args(argv)
    data = args.data
    genomes = load_genomes(data / "genomes")
    illumina = sorted(
        (int(m.group(1)), p) for p in data.glob("illumina*.contigs.fa")
        if (m := re.fullmatch(r"illumina(\d+)\.contigs\.fa", p.name))
    )
    ont_dirs = sorted((p for p in data.glob("ont*") if p.is_dir()), key=lambda p: int(p.name[3:]))
    rows, node_rows = [], []
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        genomes_fa = work / "genomes.fa"
        genomes_fa.write_text("".join(f">{g}\n{s}\n" for g, s in sorted(genomes.items())), encoding="utf-8")
        for ont_dir in ont_dirs:
            ont = ont_dir.name[3:]
            for graph_name, filename in GRAPHS:
                cfa = gfa_to_cfa(ont_dir / filename, graph_id=f"{ont}_{graph_name}")
                truth = node_truth(cfa, genomes_fa, work, f"{ont}_{graph_name}")
                for budget, contigs in illumina:
                    grads = gradients(cfa, contigs, work / f"{ont}_{budget}_{graph_name}")
                    ids = list(cfa.sequences)
                    errors = [truth[n][0] for n in ids]
                    misplaced = [truth[n][1] for n in ids]
                    row = {
                        "ont_reads": ont, "illumina_reads": str(budget), "graph": graph_name,
                        "nodes": len(ids), "misplaced_nodes": sum(misplaced),
                        "node_error_min": f"{min(errors):.4f}", "node_error_max": f"{max(errors):.4f}",
                    }
                    for g in GRADIENTS:
                        scores = [grads[n][g] for n in ids]
                        row[f"spearman_{g}"] = _fmt(spearman(scores, errors))
                        row[f"auc_misplaced_{g}"] = _fmt(auc(scores, misplaced))
                    rows.append(row)
                    for n in ids:
                        node_rows.append({
                            "ont_reads": ont, "illumina_reads": str(budget), "graph": graph_name, "node_id": n,
                            "length": len(cfa.sequences[n]), "node_error": f"{truth[n][0]:.4f}",
                            "misplaced": truth[n][1], **{g: f"{grads[n][g]:.4f}" for g in GRADIENTS},
                        })
    for path, columns, data_rows in (
        (args.output, COLUMNS, rows),
        (args.nodes_output or args.output.with_name("cross-assembly-gradient-nodes.tsv"), NODE_COLUMNS, node_rows),
    ):
        with path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(columns), delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(data_rows)
    print(f"wrote {args.output} ({len(rows)} rows)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
