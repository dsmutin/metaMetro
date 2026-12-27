#!/usr/bin/env python3
"""Check whether the ONT graph can be recovered from the augmented graph (#331).

Builds the augmented graph of each recorded Flye graph with the 4000-read
MEGAHIT contigs and the contig2fastg evidence graph, materialises the coloured
base graph at the top level and the augmented graph under ``augmented/`` (the
layout ``benchbuild phage_species_5_hybrid`` writes), then tries to recover the
base ONT graph from the augmented graph:

* by the ``origin`` column (keep nodes whose origin is not ``evidence`` and edges
  whose origin is ``base``);
* by ``assembly_source`` colours (drop nodes coloured ``illumina`` and edges
  coloured ``illumina``).

Recovery is lossless when the kept node ids, sequences, and edges (source,
target, orientation) equal those of the coloured base graph.

Known limitation: on a Flye base graph, whose nodes carry the ``dp`` coverage,
``augment_cfa`` leaves ``coverage`` empty on new evidence nodes, and CFA
validation rejects the augmented graph. The script fills those empty values
with ``0`` before painting and records that it did so.

Usage (from the repository root, with minimap2 on PATH)::

    python scripts/augmented_layout_check.py
"""

from __future__ import annotations

import argparse
import csv
import shutil
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from metametro.bench.colourings import BuildContext  # noqa: E402
from metametro.bench.materialize import materialize  # noqa: E402
from metametro.contracts.assembly import fastg_to_cfa, gfa_to_cfa  # noqa: E402
from metametro.contracts.cross_assembly import align_evidence, augment_cfa, colour_by_evidence_assembly, paint_assembly_source  # noqa: E402
from metametro.converters.cfa_to_cdbg import cfa_to_cdbg  # noqa: E402
from metametro.formats.cfa.io import dump_cfa, load_cfa  # noqa: E402
from metametro.formats.cfa.validator import parse_color_set  # noqa: E402

DATA = ROOT / "docs" / "benchmarks" / "repeat-graph"
COLUMNS = (
    "case", "base_nodes", "base_edges", "augmented_nodes", "augmented_edges",
    "evidence_nodes", "bridged_edges", "evidence_edges", "filled_empty_coverage",
    "origin_filter_nodes", "origin_filter_edges", "origin_filter_recovers_base",
    "source_filter_nodes", "source_filter_edges", "source_filter_recovers_base",
    "augmented_unitigs", "unitigs_mixing_ont_and_illumina",
    "base_identity", "augmented_identity", "base_bytes", "augmented_bytes",
)


def _topology(graph, nodes: set[str]) -> tuple[dict[str, str], set[tuple[str, str, str]]]:
    seqs = {n: graph.sequences[n] for n in nodes}
    edges = {
        (str(e["source"]), str(e["target"]), str(e.get("orientation") or "++"))
        for e in graph.edges
        if str(e["source"]) in nodes and str(e["target"]) in nodes
    }
    return seqs, edges


def _dir_bytes(path: Path) -> int:
    return sum(p.stat().st_size for p in path.rglob("*") if p.is_file())


def check_case(name: str, base, evidence, evidence_graph, work: Path, *, committed: Path | None = None) -> dict:
    if committed is not None:
        coloured = load_cfa(committed / "coloured_cfa")
        augmented = load_cfa(committed / "augmented_cfa")
    else:
        alignment = align_evidence(base, evidence, backend="minimap2", work_dir=work / name)
        coloured = paint_assembly_source(colour_by_evidence_assembly(base, alignment=alignment))
        augmented = augment_cfa(base, evidence, alignment=alignment, evidence_graph=evidence_graph)
    filled = 0
    if "coverage" in augmented.node_header:
        for row in augmented.nodes:
            if str(row.get("coverage", "")) == "":
                row["coverage"] = "0"
                filled += 1
    augmented = paint_assembly_source(augmented)

    out = work / f"bench_{name}"
    made = materialize(coloured, out, BuildContext(selected=("as_built",)))
    aug_made = materialize(augmented, out / "augmented", BuildContext(selected=("as_built",)))
    aug = load_cfa(out / "augmented" / "cfa")
    base_nodes = {str(r["node_id"]) for r in coloured.nodes}
    base_top = _topology(coloured, base_nodes)

    origin_nodes = {str(r["node_id"]) for r in aug.nodes if str(r.get("origin", "")) != "evidence"}
    origin_edges = {
        (str(e["source"]), str(e["target"]), str(e.get("orientation") or "++"))
        for e in aug.edges
        if str(e.get("origin", "")) == "base" and str(e["source"]) in origin_nodes and str(e["target"]) in origin_nodes
    }
    origin_ok = _topology(aug, origin_nodes)[0] == base_top[0] and origin_edges == base_top[1]

    illumina_ids = {int(c["color_id"]) for c in aug.colors or []
                    if c["namespace"] == "assembly_source" and c["value"] == "illumina"}
    source_nodes = {str(r["node_id"]) for r in aug.nodes
                    if not illumina_ids.intersection(parse_color_set(str(r.get("color_set", ""))))}
    # Edges are kept when both ends are kept: an edge between two ONT nodes stays an
    # ONT edge even when its assembly_source colour is illumina (a bridge).
    source_edges = {
        (str(e["source"]), str(e["target"]), str(e.get("orientation") or "++"))
        for e in aug.edges if str(e["source"]) in source_nodes and str(e["target"]) in source_nodes
    }
    source_ok = _topology(aug, source_nodes)[0] == base_top[0] and source_edges == base_top[1]

    evidence_nodes = {str(r["node_id"]) for r in aug.nodes if str(r.get("origin", "")) == "evidence"}
    cdbg = cfa_to_cdbg(aug)
    mixed = sum(1 for u in cdbg.unitigs if set(u.members) & evidence_nodes and set(u.members) - evidence_nodes)
    return {
        "case": name,
        "base_nodes": len(coloured.nodes),
        "base_edges": len(coloured.edges),
        "augmented_nodes": len(aug.nodes),
        "augmented_edges": len(aug.edges),
        "evidence_nodes": len(evidence_nodes),
        "bridged_edges": sum(1 for e in aug.edges if str(e.get("origin", "")) == "bridged"),
        "evidence_edges": sum(1 for e in aug.edges if str(e.get("origin", "")) == "evidence"),
        "filled_empty_coverage": filled,
        "origin_filter_nodes": len(origin_nodes),
        "origin_filter_edges": len(origin_edges),
        "origin_filter_recovers_base": origin_ok,
        "source_filter_nodes": len(source_nodes),
        "source_filter_edges": len(source_edges),
        "source_filter_recovers_base": source_ok,
        "augmented_unitigs": len(cdbg.unitigs),
        "unitigs_mixing_ont_and_illumina": mixed,
        "base_identity": made.identity,
        "augmented_identity": aug_made.identity,
        "base_bytes": _dir_bytes(out) - _dir_bytes(out / "augmented"),
        "augmented_bytes": _dir_bytes(out / "augmented"),
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--data", type=Path, default=DATA)
    parser.add_argument("--output", type=Path, default=DATA.parent / "augmented-layout-check.tsv")
    args = parser.parse_args(argv)
    rows = []
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        rows.append(check_case("example_cross_assembly_committed", None, None, None, work,
                               committed=ROOT / "examples" / "cross_assembly" / "data"))
        contigs = args.data / "illumina4000.contigs.fa"
        fastg = args.data / "illumina4000.contigs.fastg"
        evidence_graph = fastg_to_cfa(fastg, k=21, graph_id="megahit_illumina4000")
        for graph_name, filename in (("graph_before_rr", "graph_before_rr.gfa"), ("assembly_graph", "assembly_graph.gfa")):
            gfa = args.data / "ont4000" / filename
            rows.append(check_case(f"ont4000_{graph_name}", gfa_to_cfa(gfa, graph_id=f"ont4000_{graph_name}"),
                                   contigs, evidence_graph, work))
    with args.output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(COLUMNS), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"wrote {args.output} ({len(rows)} rows)")
    return 0


if __name__ == "__main__":
    if shutil.which("minimap2") is None:
        raise SystemExit("minimap2 executable not found on PATH")
    raise SystemExit(main())
