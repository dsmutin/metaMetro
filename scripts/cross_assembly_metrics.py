#!/usr/bin/env python3
"""Regenerate docs/benchmarks/cross-assembly-metrics.tsv (#205).

Builds a deterministic synthetic cross-assembly fixture: one 310 bp truth genome, three
60 bp ONT base nodes carrying a deterministic ~5% substitution error, one ONT base edge
n1 -> n2, and one clean Illumina evidence contig spanning n1, n2, the gap and n3.
The baseline row scores the ONT-only base graph against itself; the augmented rows score
the graph produced by colour_and_augment_by_assembly with the Illumina contig
(kmer_containment backend, and the same fixture without ONT error).

Usage (from the repository root):
    python scripts/cross_assembly_metrics.py [--output PATH]

Without --output the table is written to docs/benchmarks/cross-assembly-metrics.tsv.
"""

from __future__ import annotations

import argparse
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from metametro.bench.scoring.assembly.universal.cross_assembly import score_cross_assembly  # noqa: E402
from metametro.contracts.cross_assembly import colour_and_augment_by_assembly  # noqa: E402
from metametro.formats.cfa.model import CfaGraph  # noqa: E402

DEFAULT_OUTPUT = ROOT / "docs" / "benchmarks" / "cross-assembly-metrics.tsv"

S1 = "ACGTTAGCGATGCTAGGCAATCGTACGTTGCTAAGTCGATCCGATGCTAGGCAATCGTAC"
S2 = "TTGGCAAATCCGATGGCCTTAGGCAATCCGAACTTGCTAGGATCCGAATCCGATGGCCTT"
S3 = "GCTAGGAATCCGTTAGCGAATGGCTAGCATGTCAGTCGATCCTAGGAATCCGTTAGCGAA"
GAP1 = "AAAACCCCGGGGTTTTAAAACCCCGGGGTTTTAAAACCCC"
GAP2 = "TTTTGGGGCCCCAAAATTTTGGGGCCCCAAAATTTTGGGG"
TAIL = "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTAC"

COLUMNS = [
    "run_id",
    "mode",
    "base_nodes",
    "augmented_nodes",
    "added_nodes",
    "base_edges",
    "augmented_edges",
    "added_edges",
    "total_bridges",
    "correct_bridges",
    "chimeric_bridges",
    "bridge_precision",
    "chimeric_rate",
    "base_genome_cov_frac",
    "augmented_genome_cov_frac",
    "coverage_gain",
    "base_unitig_n50",
    "augmented_unitig_n50",
    "evidence_group_precision",
    "evidence_group_recall",
    "confirmed_edge_precision",
    "support_bin_accuracy_mid",
    "support_bin_accuracy_high",
    "identity_error_mae",
    "chimeric_rate_span_ge1",
    "chimeric_rate_span_ge2",
    "tool_status",
]


def mutate_5pct(seq: str) -> str:
    """Deterministic ~5% substitution error: every 20th base starting at offset 10."""
    flip = {"A": "C", "C": "G", "G": "T", "T": "A"}
    arr = list(seq)
    for i in range(10, len(arr), 20):
        arr[i] = flip[arr[i]]
    return "".join(arr)


def truth_genome() -> str:
    return S1 + GAP1 + S2 + GAP2 + S3 + TAIL


def base_graph(noisy: bool) -> CfaGraph:
    seqs = {"n1": S1, "n2": S2, "n3": S3}
    if noisy:
        seqs = {k: mutate_5pct(v) for k, v in seqs.items()}
    return CfaGraph(
        metadata={
            "schema_version": "1.0",
            "graph_id": "ont_fixture_noisy" if noisy else "ont_fixture_exact",
            "graph_type": "repeat_graph",
            "k": 15,
            "features": {"node": {}, "edge": {"orientation": "str", "overlap": "int"}},
        },
        sequences=seqs,
        nodes=[{"node_id": "n1"}, {"node_id": "n2"}, {"node_id": "n3"}],
        edges=[{"edge_id": "e1", "source": "n1", "target": "n2", "orientation": "++", "overlap": "0"}],
        node_header=["node_id"],
        edge_header=["edge_id", "source", "target", "orientation", "overlap"],
    )


def tool_status() -> str:
    parts = []
    for tool in ("samovar", "flye", "megahit", "megahit_toolkit", "minimap2"):
        parts.append(f"{tool}={'present' if shutil.which(tool) else 'absent'}")
    return ";".join(parts)


def _row(run_id: str, mode: str, m, status: str) -> list[str]:
    span = m.chimeric_rate_by_span_threshold
    mid = m.support_bin_accuracy.get("mid")
    high = m.support_bin_accuracy.get("high")
    values = [
        run_id,
        mode,
        m.base_nodes,
        m.augmented_nodes,
        m.added_nodes,
        m.base_edges,
        m.augmented_edges,
        m.added_edges,
        m.total_bridges,
        m.correct_bridges,
        m.chimeric_bridges,
        f"{m.bridge_precision:.4f}",
        f"{m.chimeric_rate:.4f}",
        f"{m.base_genome_cov_frac:.4f}",
        f"{m.augmented_genome_cov_frac:.4f}",
        f"{m.coverage_gain:.4f}",
        m.base_unitig_n50,
        m.augmented_unitig_n50,
        f"{m.evidence_group_precision:.4f}",
        f"{m.evidence_group_recall:.4f}",
        f"{m.confirmed_edge_precision:.4f}",
        "NA" if mid is None else f"{mid:.4f}",
        "NA" if high is None else f"{high:.4f}",
        f"{m.identity_error_mae:.4f}",
        f"{span.get(1, 0.0):.4f}",
        f"{span.get(2, 0.0):.4f}",
        status,
    ]
    return [str(v) for v in values]


def build_table() -> str:
    genome = truth_genome()
    truth = {"phage_fixture": genome}
    evidence = {"illumina_c1": genome}
    status = tool_status()
    rows = []

    noisy = base_graph(noisy=True)
    baseline = score_cross_assembly(noisy, noisy, truth_genomes=truth, evidence_sequences=evidence)
    rows.append(_row("ont_5pct_baseline", "baseline_ont_only", baseline, "synthetic_5pct_ont_fixture;" + status))

    res = colour_and_augment_by_assembly(noisy, evidence, backend="kmer_containment", params={"k": 15})
    aug = score_cross_assembly(noisy, res.augmented, truth_genomes=truth, evidence_sequences=evidence)
    rows.append(
        _row("ont_5pct_plus_illumina", "augmented_ont_illumina", aug, "synthetic_5pct_ont_fixture;kmer_containment_k15;" + status)
    )

    exact = base_graph(noisy=False)
    res_exact = colour_and_augment_by_assembly(exact, evidence, backend="kmer_containment", params={"k": 15})
    aug_exact = score_cross_assembly(exact, res_exact.augmented, truth_genomes=truth, evidence_sequences=evidence)
    rows.append(_row("clean_exact_fixture", "augmented_exact_fixture", aug_exact, "kmer_containment_k15;" + status))

    lines = ["\t".join(COLUMNS)] + ["\t".join(r) for r in rows]
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args(argv)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(build_table(), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
