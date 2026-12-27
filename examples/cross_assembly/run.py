#!/usr/bin/env python3
"""End-to-end cross-assembly example: gradient colouring, augmentation, DOT + SVG rendering (#204, #333)."""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from metametro.contracts.cross_assembly import (  # noqa: E402
    colour_and_augment_by_assembly,
    render_cross_assembly_dot,
)
from metametro.formats.cfa.model import CfaGraph  # noqa: E402
from metametro.formats.cfa.validator import parse_color_set  # noqa: E402

PALETTE = {"ont": "#4C78A8", "illumina": "#F58518", "both": "#54A24B"}


def _toy_graph() -> tuple[CfaGraph, dict[str, str]]:
    n1 = "ACGTTAGCGATGCTAGGCAATCGTACGTTGCTAAGTCGATCCGATGCTAGGCAATCGTAC"
    n2 = "TTGGCAAATCCGATGGCCTTAGGCAATCCGAACTTGCTAGGATCCGAATCCGATGGCCTT"
    n3 = "GCTAGGAATCCGTTAGCGAATGGCTAGCATGTCAGTCGATCCTAGGAATCCGTTAGCGAA"
    n4 = "CCAGTCATGCGATTCGAGCTAACGTCAGTCGATCGAATCGTAGCTGATCGATGCTAGCTA"
    base = CfaGraph(
        metadata={
            "schema_version": "1.0",
            "graph_id": "example_ont_base",
            "graph_type": "repeat_graph",
            "k": 15,
            "features": {"node": {}, "edge": {"orientation": "str", "overlap": "int"}},
        },
        node_header=["node_id"],
        nodes=[{"node_id": "n1"}, {"node_id": "n2"}, {"node_id": "n3"}, {"node_id": "n4"}],
        edge_header=["edge_id", "source", "target", "orientation", "overlap"],
        edges=[
            {"edge_id": "e1", "source": "n1", "target": "n2", "orientation": "++", "overlap": "0"},
            {"edge_id": "e2", "source": "n3", "target": "n4", "orientation": "++", "overlap": "0"},
        ],
        sequences={"n1": n1, "n2": n2, "n3": n3, "n4": n4},
        colors=[],
    )
    extra = "CCCCCCCCCCGGGGGGGGGGATATATATATCCCCCCCCCCGGGGGGGGGGATATATATAT"
    evidence = {
        "ill_c1": n1 + "AAAA" + n2 + "TTTT" + n3 + extra,
    }
    return base, evidence


def _render_svg(graph: CfaGraph) -> str:
    """Render a clean standalone SVG showing ``assembly_source`` colours for nodes and edges."""
    cid_to_src = {
        int(c["color_id"]): str(c["value"])
        for c in (graph.colors or [])
        if c["namespace"] == "assembly_source"
    }
    nodes = list(graph.nodes)
    spacing_x = 180
    width = max(560, 120 + spacing_x * len(nodes))
    height = 240
    pos: dict[str, tuple[int, int]] = {}
    svg_parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        '  <rect width="100%" height="100%" fill="#ffffff"/>',
        '  <text x="20" y="28" font-family="Helvetica, Arial, sans-serif" font-size="15" font-weight="bold" fill="#222">Cross-Assembly Origin (assembly_source)</text>',
        '  <g font-family="Helvetica, Arial, sans-serif" font-size="12">',
        '    <rect x="20" y="42" width="14" height="14" fill="#4C78A8"/><text x="40" y="54" fill="#222">ont (base only)</text>',
        '    <rect x="160" y="42" width="14" height="14" fill="#54A24B"/><text x="180" y="54" fill="#222">both (shared / confirmed)</text>',
        '    <rect x="360" y="42" width="14" height="14" fill="#F58518"/><text x="380" y="54" fill="#222">illumina (evidence / bridged)</text>',
        '  </g>',
    ]
    for idx, row in enumerate(nodes):
        nid = str(row["node_id"])
        pos[nid] = (80 + idx * spacing_x, 140)
    for erow in graph.edges:
        src, dst = str(erow["source"]), str(erow["target"])
        if src not in pos or dst not in pos:
            continue
        x1, y1 = pos[src]
        x2, y2 = pos[dst]
        cids = parse_color_set(str(erow.get("color_set", "")))
        esrc = next((cid_to_src[c] for c in cids if c in cid_to_src), "ont")
        ecolor = PALETTE.get(esrc, "#666666")
        dash = ' stroke-dasharray="6,4"' if esrc == "illumina" else ""
        sw = "3.5" if esrc == "both" else "2.2"
        mx, my = (x1 + x2) // 2, y1 - 24
        svg_parts.append(
            f'  <line x1="{x1 + 55}" y1="{y1}" x2="{x2 - 55}" y2="{y2}" stroke="{ecolor}" stroke-width="{sw}"{dash}/>'
        )
        svg_parts.append(
            f'  <text x="{mx}" y="{my}" text-anchor="middle" font-family="Helvetica, Arial, sans-serif" font-size="11" fill="{ecolor}">{esrc}</text>'
        )
    for row in nodes:
        nid = str(row["node_id"])
        cx, cy = pos[nid]
        cids = parse_color_set(str(row.get("color_set", "")))
        nsrc = next((cid_to_src[c] for c in cids if c in cid_to_src), "ont")
        color = PALETTE.get(nsrc, "#999999")
        cfrac = float(row.get("evidence_cov_frac", 0.0) or 0.0)
        short_id = nid if len(nid) <= 14 else nid[:12] + ".."
        svg_parts.append(
            f'  <rect x="{cx - 55}" y="{cy - 26}" width="110" height="52" rx="6" fill="{color}" stroke="#222" stroke-width="1.2"/>'
        )
        svg_parts.append(
            f'  <text x="{cx}" y="{cy - 4}" text-anchor="middle" font-family="Helvetica, Arial, sans-serif" font-size="11" font-weight="bold" fill="#fff">{short_id}</text>'
        )
        svg_parts.append(
            f'  <text x="{cx}" y="{cy + 14}" text-anchor="middle" font-family="Helvetica, Arial, sans-serif" font-size="10" fill="#fff">{nsrc} ({cfrac:.2f})</text>'
        )
    svg_parts.append("</svg>")
    return "\n".join(svg_parts) + "\n"


def run() -> int:
    out_dir = Path(__file__).resolve().parent / "data"
    base, evidence = _toy_graph()
    res = colour_and_augment_by_assembly(
        base,
        evidence,
        backend="kmer_containment",
        params={"k": 15},
        min_unaligned=50,
        min_span_count=1,
        output_dir=out_dir,
        output_mode="separate",
    )
    dot_text = render_cross_assembly_dot(res.augmented)
    (out_dir / "cross_assembly.dot").write_text(dot_text, encoding="utf-8")
    svg_text = _render_svg(res.augmented)
    (out_dir / "cross_assembly.svg").write_text(svg_text, encoding="utf-8")
    summary = {
        "status": "ok",
        "coloured_nodes": len(res.coloured.nodes),
        "coloured_edges": len(res.coloured.edges),
        "augmented_nodes": len(res.augmented.nodes),
        "augmented_edges": len(res.augmented.edges),
        "bridge_candidates": len(res.bridges),
        "dot": str((out_dir / "cross_assembly.dot").relative_to(ROOT)),
        "svg": str((out_dir / "cross_assembly.svg").relative_to(ROOT)),
    }
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(run())
