"""Colour a CFA from Kraken2 or Kaiju contig calls.

These colours are classifier evidence. They are not simulation taxon ids.
A half-community database is the full parent pin's ``db`` genomes; the
metagenome and graph may be the half set.
"""

from __future__ import annotations

import shutil
import subprocess
from pathlib import Path
from typing import Mapping

from metametro.contracts.color_weights import format_weight
from metametro.contracts.colouring import paint_namespace
from metametro.errors import ContractError
from metametro.formats.cfa.model import CfaGraph


def parse_kraken2_hits(path: Path) -> dict[str, dict[int, float]]:
    """Map sequence id to taxid -> share of hitlist k-mers.

    The share divides the k-mers counted for a taxid by all k-mers in the
    hitlist, unclassified k-mers (taxid 0) included. Taxid 0 itself gets no
    entry. A line without the k-mer column uses the classified taxid with
    weight 1.
    """
    found: dict[str, dict[int, float]] = {}
    text = Path(path).read_text(encoding="utf-8", errors="replace")
    if text.strip() == "":
        raise ContractError([f"empty Kraken2 output: {path}"])
    for line in text.splitlines():
        if not line.strip():
            continue
        parts = line.split("\t")
        if len(parts) < 3:
            raise ContractError([f"kraken2 line has fewer than 3 columns: {line[:80]}"])
        seq_id = parts[1]
        taxa: dict[int, int] = {}
        total = 0
        if len(parts) >= 5:
            for token in parts[4].split():
                if ":" not in token:
                    continue
                tax_token, count_token = token.split(":", 1)
                if not tax_token.lstrip("-").isdigit() or not count_token.lstrip("-").isdigit():
                    continue
                tax_id = int(tax_token)
                count = int(count_token)
                if count <= 0:
                    continue
                total += count
                if tax_id != 0:
                    taxa[tax_id] = taxa.get(tax_id, 0) + count
        if not taxa and parts[0] == "C":
            tax_id = int(parts[2])
            if tax_id != 0:
                taxa[tax_id] = 1
                total = 1
        found[seq_id] = {tax_id: taxa[tax_id] / total for tax_id in sorted(taxa)} if total else {}
    return found


def parse_kraken2_output(path: Path) -> dict[str, list[int]]:
    """Map sequence id to taxids with positive k-mer mass.

    A line without the k-mer column uses the classified taxid. Taxid 0 is
    dropped. Unclassified rows contribute no colour.
    """
    return {seq_id: sorted(hits) for seq_id, hits in parse_kraken2_hits(path).items()}


def parse_kaiju_output(path: Path) -> dict[str, list[int]]:
    """Map sequence id to the classified Kaiju taxid. Unclassified rows are empty."""
    found: dict[str, list[int]] = {}
    text = Path(path).read_text(encoding="utf-8", errors="replace")
    if text.strip() == "":
        raise ContractError([f"empty Kaiju output: {path}"])
    for line in text.splitlines():
        if not line.strip():
            continue
        parts = line.split("\t")
        if len(parts) < 3:
            raise ContractError([f"kaiju line has fewer than 3 columns: {line[:80]}"])
        seq_id = parts[1]
        if parts[0] == "C":
            tax_id = int(parts[2])
            found[seq_id] = [] if tax_id == 0 else [tax_id]
        else:
            found[seq_id] = []
    return found


def colour_from_calls(
    cfa: CfaGraph,
    calls: Mapping[str, list[int]],
    *,
    namespace: str,
    operation: str = "merge",
) -> CfaGraph:
    """Paint taxid colours from a contig-id map. Missing ids stay uncoloured.

    A non-empty map in which no id is a CFA node id raises ``ContractError``:
    such a file belongs to another graph, and painting it would add an empty layer.
    """
    node_ids = {row["node_id"] for row in cfa.nodes}
    if calls and not node_ids.intersection(calls):
        raise ContractError([f"no sequence id in the {namespace} output is a CFA node id"])
    node_values = {row["node_id"]: [str(tax_id) for tax_id in calls.get(row["node_id"], [])] for row in cfa.nodes}
    by_node = {node_id: set(values) for node_id, values in node_values.items()}
    edge_values: dict[str, list[str]] = {}
    for row in cfa.edges:
        shared = sorted(by_node.get(row["source"], set()) & by_node.get(row["target"], set()))
        edge_values[row["edge_id"]] = shared
    return paint_namespace(cfa, node_values, edge_values, namespace=namespace, operation=operation)


def write_node_fasta(cfa: CfaGraph, path: Path) -> Path:
    """Write CFA node sequences as FASTA. Headers are ``node_id``."""
    path.parent.mkdir(parents=True, exist_ok=True)
    lines: list[str] = []
    for row in cfa.nodes:
        node_id = row["node_id"]
        sequence = cfa.sequences[node_id]
        lines.append(f">{node_id}")
        for start in range(0, len(sequence), 80):
            lines.append(sequence[start : start + 80])
    if not lines:
        raise ContractError(["classifier colouring needs at least one node"])
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def colour_from_kraken2_file(cfa: CfaGraph, path: Path, *, operation: str = "merge") -> CfaGraph:
    """Paint ``kraken2`` colours from an existing Kraken2 contig output."""
    return colour_from_calls(cfa, parse_kraken2_output(path), namespace="kraken2", operation=operation)


def colour_from_kaiju_file(cfa: CfaGraph, path: Path, *, operation: str = "merge") -> CfaGraph:
    """Paint ``kaiju`` colours from an existing Kaiju contig output."""
    return colour_from_calls(cfa, parse_kaiju_output(path), namespace="kaiju", operation=operation)


def run_kraken2(fasta: Path, db: Path, output: Path, *, threads: int = 4) -> Path:
    """Classify ``fasta`` with Kraken2. ``kraken2`` must be on PATH."""
    program = shutil.which("kraken2")
    if program is None:
        raise ContractError(["kraken2 is not on PATH"])
    if not (Path(db) / "hash.k2d").is_file():
        raise ContractError([f"Kraken2 database is missing hash.k2d: {db}"])
    output.parent.mkdir(parents=True, exist_ok=True)
    report = output.with_suffix(".report")
    completed = subprocess.run(
        [
            program,
            "--db",
            str(db),
            "--threads",
            str(threads),
            "--report",
            str(report),
            "--output",
            str(output),
            str(fasta),
        ],
        check=False,
        capture_output=True,
        text=True,
    )
    if completed.returncode != 0:
        raise ContractError([f"kraken2 exited {completed.returncode}: {(completed.stderr or '').strip()}"])
    if not output.is_file() or output.stat().st_size == 0:
        raise ContractError([f"kraken2 wrote no output: {output}"])
    return output


def run_kaiju(fasta: Path, db: Path, output: Path, *, threads: int = 4) -> Path:
    """Classify ``fasta`` with Kaiju. ``kaiju`` must be on PATH."""
    program = shutil.which("kaiju")
    if program is None:
        raise ContractError(["kaiju is not on PATH"])
    fmi = next(Path(db).glob("*.fmi"), None)
    nodes = Path(db) / "nodes.dmp"
    if fmi is None:
        raise ContractError([f"Kaiju FM-index is missing under {db}"])
    if not nodes.is_file():
        taxonomy = Path(db) / "taxonomy" / "nodes.dmp"
        if taxonomy.is_file():
            nodes = taxonomy
        else:
            raise ContractError([f"Kaiju nodes.dmp is missing under {db}"])
    output.parent.mkdir(parents=True, exist_ok=True)
    completed = subprocess.run(
        [
            program,
            "-t",
            str(nodes),
            "-f",
            str(fmi),
            "-i",
            str(fasta),
            "-z",
            str(threads),
            "-o",
            str(output),
        ],
        check=False,
        capture_output=True,
        text=True,
    )
    if completed.returncode != 0:
        raise ContractError([f"kaiju exited {completed.returncode}: {(completed.stderr or '').strip()}"])
    if not output.is_file() or output.stat().st_size == 0:
        raise ContractError([f"kaiju wrote no output: {output}"])
    return output


def colour_from_kraken2_file_weighted(cfa: CfaGraph, path: Path, *, operation: str = "merge") -> CfaGraph:
    """Paint ``kraken2`` colours and store each taxid's hitlist share as its weight.

    Node weights are the hitlist shares. An edge gets the smaller of the two
    endpoint shares for each taxid both endpoints carry.
    """
    hits = parse_kraken2_hits(path)
    calls = {seq_id: sorted(values) for seq_id, values in hits.items()}
    painted = colour_from_calls(cfa, calls, namespace="kraken2", operation=operation)
    color_of = {
        row["value"]: int(row["color_id"])
        for row in painted.colors or []
        if row.get("namespace") == "kraken2"
    }
    kept = [dict(row) for row in painted.color_weights or [] if int(row["color_id"]) not in set(color_of.values())]
    rows: list[dict[str, str]] = []
    node_share: dict[str, dict[int, float]] = {}
    for row in painted.nodes:
        shares = hits.get(row["node_id"], {})
        node_share[row["node_id"]] = shares
        for tax_id in sorted(shares):
            if str(tax_id) in color_of:
                rows.append({
                    "target_type": "node",
                    "target_id": row["node_id"],
                    "color_id": str(color_of[str(tax_id)]),
                    "weight": format_weight(shares[tax_id]),
                })
    for row in painted.edges:
        left = node_share.get(row["source"], {})
        right = node_share.get(row["target"], {})
        for tax_id in sorted(set(left) & set(right)):
            if str(tax_id) in color_of:
                rows.append({
                    "target_type": "edge",
                    "target_id": row["edge_id"],
                    "color_id": str(color_of[str(tax_id)]),
                    "weight": format_weight(min(left[tax_id], right[tax_id])),
                })
    painted.color_weights = kept + rows
    from metametro.formats.cfa.validator import validate_cfa

    validate_cfa(painted)
    return painted
