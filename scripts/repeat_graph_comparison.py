#!/usr/bin/env python3
"""Compare Flye ``graph_before_rr.gfa`` with ``assembly_graph.gfa`` of one Flye run (#319).

For every ONT budget directory ``<data>/ont<N>/`` that holds both GFA files, and
for every Illumina budget ``<data>/illumina<M>.contigs.fa``, the script writes one
row per (ONT budget, Illumina budget, graph) with:

* structure: segments, links, segment length minimum / median / maximum, segments
  shorter than 10 kb, ``strand_junction_counts`` (branch and join nodes),
  ``directed_bubble_sources``, and the ``cfa_to_cdbg`` compaction result;
* the Flye ``dp`` depth tag (stored as node ``coverage`` by ``gfa_to_cfa``);
* Illumina matching through ``align_evidence`` (minimap2 ``asm20``, secondary hits
  kept): Illumina contigs with a primary alignment, base nodes wholly contained in
  one primary alignment, secondary alignments, and secondary alignments on nodes
  that minimap2 places on more than one genome;
* subtask-4 signals from ``colour_by_evidence_assembly_with_bridges``:
  ``evidence_cov_frac`` distribution, ``evidence_group`` count, confirmed edges,
  and bridge candidates;
* genome correspondence: minimap2 ``asm5`` of the segments against the pinned
  genomes; a segment is multi-genome when at least two genomes each carry 10% or
  more of its aligned segment bases, and the fraction of each genome covered by
  segments is reported.

It also writes the segment mapping between the two graphs of one run (minimap2
``asm5`` of ``graph_before_rr`` segments on ``assembly_graph`` segments) and, on
stdout, the short-segment removal check.

Usage (from the repository root, with minimap2 on PATH)::

    python scripts/repeat_graph_comparison.py
    python scripts/repeat_graph_comparison.py --output /tmp/repeat-graph-comparison.tsv
"""

from __future__ import annotations

import argparse
import csv
import re
import shutil
import statistics
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from metametro.contracts.assembly import (  # noqa: E402
    directed_bubble_sources,
    gfa_to_cfa,
    load_genomes,
    strand_junction_counts,
)
from metametro.contracts.cross_assembly import (  # noqa: E402
    align_evidence,
    colour_by_evidence_assembly_with_bridges,
    secondary_alignments,
)
from metametro.converters.cfa_to_cdbg import cfa_to_cdbg  # noqa: E402
from metametro.errors import ContractError  # noqa: E402

DATA = ROOT / "docs" / "benchmarks" / "repeat-graph"
GRAPHS = (("graph_before_rr", "graph_before_rr.gfa"), ("assembly_graph", "assembly_graph.gfa"))
SHORT = 10_000

COLUMNS = (
    "ont_reads", "illumina_reads", "graph", "segments", "links",
    "length_min", "length_median", "length_max", "segments_below_10kb",
    "branch_nodes", "join_nodes", "bubble_sources", "cdbg_unitigs", "cdbg_links", "compaction",
    "dp_min", "dp_median", "dp_max",
    "illumina_contigs", "illumina_contigs_aligned", "illumina_contigs_aligned_frac",
    "nodes_contained_in_one_contig", "secondary_alignments", "secondary_on_multi_genome_nodes",
    "cov_frac_min", "cov_frac_median", "cov_frac_max", "nodes_cov_frac_ge_0.5",
    "evidence_groups", "confirmed_edges", "bridge_candidates",
    "nodes_single_genome", "nodes_multi_genome", "nodes_unmapped", "genome_coverage",
)


def _minimap2() -> str:
    binary = shutil.which("minimap2")
    if binary is None:
        raise ContractError(["minimap2 executable not found on PATH"])
    return binary


def _segments_fasta(gfa: Path, fasta: Path) -> dict[str, str]:
    sequences: dict[str, str] = {}
    for line in gfa.read_text(encoding="utf-8").splitlines():
        fields = line.split("\t")
        if fields[0] == "S":
            sequences[fields[1]] = fields[2]
    fasta.write_text("".join(f">{name}\n{seq}\n" for name, seq in sorted(sequences.items())), encoding="utf-8")
    return sequences


def _paf(preset: str, target: Path, query: Path) -> list[list[str]]:
    done = subprocess.run(
        [_minimap2(), "-x", preset, "-c", "--secondary=yes", str(target), str(query)],
        capture_output=True, text=True, check=False,
    )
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
    if start is not None:
        total += end - start
    return total


def _node_key(name: str) -> tuple[int, str]:
    digits = re.sub(r"\D", "", name)
    return (int(digits) if digits else 0, name)


def genome_placement(gfa: Path, genomes_fa: Path, genomes: dict[str, str], work: Path) -> dict:
    """Place every segment on the pinned genomes with minimap2 asm5."""
    query = work / (gfa.parent.name + "_" + gfa.stem + ".segments.fa")
    sequences = _segments_fasta(gfa, query)
    per_node: dict[str, dict[str, list[tuple[int, int]]]] = defaultdict(lambda: defaultdict(list))
    per_genome: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for row in _paf("asm5", genomes_fa, query):
        per_node[row[0]][row[5]].append((int(row[2]), int(row[3])))
        per_genome[row[5]].append((int(row[7]), int(row[8])))
    multi: set[str] = set()
    unmapped = 0
    for node in sequences:
        bases = {g: _union(ivs) for g, ivs in per_node.get(node, {}).items()}
        total = sum(bases.values())
        if not total:
            unmapped += 1
        elif sum(1 for b in bases.values() if b >= 0.10 * total) >= 2:
            multi.add(node)
    coverage = ",".join(f"{g}:{_union(per_genome.get(g, [])) / len(genomes[g]):.4f}" for g in sorted(genomes))
    return {
        "multi": multi,
        "nodes_single_genome": len(sequences) - len(multi) - unmapped,
        "nodes_multi_genome": len(multi),
        "nodes_unmapped": unmapped,
        "genome_coverage": coverage,
    }


def segment_mapping(before: Path, final: Path, work: Path) -> list[dict[str, str]]:
    """Map ``graph_before_rr`` segments onto ``assembly_graph`` segments by minimap2 asm5."""
    query = work / (before.parent.name + ".before.fa")
    target = work / (before.parent.name + ".final.fa")
    before_seqs = _segments_fasta(before, query)
    _segments_fasta(final, target)
    hits: dict[str, dict[str, list[tuple[int, int]]]] = defaultdict(lambda: defaultdict(list))
    ident: dict[tuple[str, str], list[tuple[int, int]]] = defaultdict(list)
    for row in _paf("asm5", target, query):
        hits[row[0]][row[5]].append((int(row[2]), int(row[3])))
        ident[(row[0], row[5])].append((int(row[9]), int(row[10])))
    rows = []
    for node in sorted(before_seqs, key=_node_key):
        targets = hits.get(node, {})
        if not targets:
            rows.append({"before_rr_segment": node, "assembly_graph_segment": "unmapped",
                         "query_aligned_frac": "0.0000", "identity": "0.0000", "n_targets": "0"})
            continue
        covered = {t: _union(ivs) for t, ivs in targets.items()}
        best = max(sorted(covered), key=lambda t: covered[t])
        matches = sum(m for m, _ in ident[(node, best)])
        blocks = sum(b for _, b in ident[(node, best)])
        rows.append({
            "before_rr_segment": node,
            "assembly_graph_segment": best,
            "query_aligned_frac": f"{covered[best] / len(before_seqs[node]):.4f}",
            "identity": f"{matches / blocks if blocks else 0.0:.4f}",
            "n_targets": str(len(covered)),
        })
    return rows


def _namespace_values(graph, namespace: str) -> set[str]:
    return {str(c["value"]) for c in graph.colors or [] if c["namespace"] == namespace}


def compare_row(ont: str, illumina: str, graph_name: str, gfa: Path, contigs: Path, placement: dict, work: Path) -> dict:
    cfa = gfa_to_cfa(gfa, graph_id=f"{ont}_{graph_name}")
    cdbg = cfa_to_cdbg(cfa)
    lengths = sorted(len(s) for s in cfa.sequences.values())
    depths = sorted(float(row["coverage"]) for row in cfa.nodes) if "coverage" in cfa.node_header else []
    junctions = strand_junction_counts(cfa.edges)
    alignment = align_evidence(cfa, contigs, backend="minimap2", work_dir=work / f"{ont}_{illumina}_{graph_name}")
    primary = [rec for rec in alignment.records if rec.is_primary]
    secondary = secondary_alignments(alignment)
    n_contigs = sum(1 for line in contigs.read_text(encoding="utf-8").splitlines() if line.startswith(">"))
    aligned_contigs = {rec.evidence_id for rec in primary}
    contained = {rec.node_id for rec in primary if rec.tstart == 0 and rec.tend >= len(cfa.sequences[rec.node_id])}
    coloured, bridges = colour_by_evidence_assembly_with_bridges(cfa, alignment=alignment)
    fracs = sorted(float(row["evidence_cov_frac"]) for row in coloured.nodes)
    confirmed = sum(1 for edge in coloured.edges if int(edge.get("evidence_span_count", 0) or 0) > 0)
    return {
        "ont_reads": ont,
        "illumina_reads": illumina,
        "graph": graph_name,
        "segments": len(cfa.nodes),
        "links": len(cfa.edges),
        "length_min": lengths[0],
        "length_median": int(statistics.median(lengths)),
        "length_max": lengths[-1],
        "segments_below_10kb": sum(1 for x in lengths if x < SHORT),
        "branch_nodes": junctions["branch_nodes"],
        "join_nodes": junctions["join_nodes"],
        "bubble_sources": len(directed_bubble_sources(cfa.edges)),
        "cdbg_unitigs": len(cdbg.unitigs),
        "cdbg_links": len(cdbg.links),
        "compaction": cdbg.metadata.get("compaction", ""),
        "dp_min": f"{depths[0]:g}" if depths else "",
        "dp_median": f"{statistics.median(depths):g}" if depths else "",
        "dp_max": f"{depths[-1]:g}" if depths else "",
        "illumina_contigs": n_contigs,
        "illumina_contigs_aligned": len(aligned_contigs),
        "illumina_contigs_aligned_frac": f"{len(aligned_contigs) / n_contigs if n_contigs else 0.0:.4f}",
        "nodes_contained_in_one_contig": len(contained),
        "secondary_alignments": len(secondary),
        "secondary_on_multi_genome_nodes": sum(1 for rec in secondary if rec.node_id in placement["multi"]),
        "cov_frac_min": f"{fracs[0]:.4f}",
        "cov_frac_median": f"{statistics.median(fracs):.4f}",
        "cov_frac_max": f"{fracs[-1]:.4f}",
        "nodes_cov_frac_ge_0.5": sum(1 for x in fracs if x >= 0.5),
        "evidence_groups": len(_namespace_values(coloured, "evidence_group")),
        "confirmed_edges": confirmed,
        "bridge_candidates": len(bridges),
        "nodes_single_genome": placement["nodes_single_genome"],
        "nodes_multi_genome": placement["nodes_multi_genome"],
        "nodes_unmapped": placement["nodes_unmapped"],
        "genome_coverage": placement["genome_coverage"],
    }


def short_segment_check(gfa: Path, work: Path) -> str:
    """Remove segments shorter than 10 kb and report whether the result still loads as a graph."""
    lines = gfa.read_text(encoding="utf-8").splitlines()
    short = {f[1] for f in (line.split("\t") for line in lines) if f[0] == "S" and len(f[2]) < SHORT}
    kept = []
    dropped_links = 0
    for line in lines:
        f = line.split("\t")
        if f[0] == "S" and f[1] in short:
            continue
        if f[0] == "L" and (f[1] in short or f[3] in short):
            dropped_links += 1
            continue
        if f[0] == "P":
            continue
        kept.append(line)
    out = work / (gfa.parent.name + "_" + gfa.stem + ".no_short.gfa")
    out.write_text("\n".join(kept) + "\n", encoding="utf-8")
    try:
        cfa = gfa_to_cfa(out, graph_id="filtered")
        status = f"loads ({len(cfa.nodes)} segments, {len(cfa.edges)} links)"
    except ContractError as exc:
        status = "rejected: " + "; ".join(exc.errors)
    return f"short_filter\t{gfa.parent.name}\t{gfa.name}\tshort_segments={len(short)}\tlinks_dropped={dropped_links}\t{status}"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--data", type=Path, default=DATA,
                        help="directory with ont<N>/, illumina<M>.contigs.fa, and genomes/")
    parser.add_argument("--output", type=Path, default=DATA.parent / "repeat-graph-comparison.tsv")
    parser.add_argument("--mapping-output", type=Path, default=None, help="segment mapping TSV (default beside --output)")
    args = parser.parse_args(argv)
    data = args.data
    genomes = load_genomes(data / "genomes")
    illumina = sorted(
        (int(m.group(1)), p)
        for p in data.glob("illumina*.contigs.fa")
        if (m := re.fullmatch(r"illumina(\d+)\.contigs\.fa", p.name))
    )
    ont_dirs = sorted(
        (p for p in data.glob("ont*") if p.is_dir() and all((p / name).is_file() for _, name in GRAPHS)),
        key=lambda p: int(p.name[3:]),
    )
    rows: list[dict] = []
    mapping: list[dict] = []
    notes: list[str] = []
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        genomes_fa = work / "genomes.fa"
        genomes_fa.write_text("".join(f">{g}\n{s}\n" for g, s in sorted(genomes.items())), encoding="utf-8")
        for ont_dir in ont_dirs:
            ont = ont_dir.name[3:]
            placements = {}
            for graph_name, filename in GRAPHS:
                gfa = ont_dir / filename
                placements[graph_name] = genome_placement(gfa, genomes_fa, genomes, work)
                notes.append(short_segment_check(gfa, work))
            for row in segment_mapping(ont_dir / GRAPHS[0][1], ont_dir / GRAPHS[1][1], work):
                mapping.append({"ont_reads": ont, **row})
            for budget, contigs in illumina:
                for graph_name, filename in GRAPHS:
                    rows.append(
                        compare_row(ont, str(budget), graph_name, ont_dir / filename, contigs, placements[graph_name], work)
                    )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(COLUMNS), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    mapping_path = args.mapping_output or args.output.with_name("repeat-graph-segment-mapping.tsv")
    with mapping_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["ont_reads", "before_rr_segment", "assembly_graph_segment", "query_aligned_frac", "identity", "n_targets"],
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(mapping)
    for note in notes:
        print(note)
    print(f"wrote {args.output} ({len(rows)} rows) and {mapping_path} ({len(mapping)} rows)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
