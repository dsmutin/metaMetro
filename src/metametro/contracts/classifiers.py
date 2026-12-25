"""Colour a CFA from Kraken2, Kaiju, or Metax contig calls.

These colours are classifier evidence. They are not simulation taxon ids.
A half-community database is the full parent pin's ``db`` genomes; the
metagenome and graph may be the half set.
"""

from __future__ import annotations

import gzip
import math
import shutil
import subprocess
from pathlib import Path
from typing import Mapping

from metametro.contracts.color_weights import format_weight
from metametro.contracts.colouring import paint_namespace
from metametro.errors import ContractError
from metametro.formats.cfa.model import CfaGraph

_METAX_HEADER_FIRST = frozenset({"read_id", "read", "seq", "seq_id", "query"})


def _read_text_maybe_gzip(path: Path) -> str:
    """Read UTF-8 text from ``path``, transparently decompressing gzip files."""
    raw = Path(path).read_bytes()
    if raw[:2] == b"\x1f\x8b":
        return gzip.decompress(raw).decode("utf-8", errors="replace")
    return raw.decode("utf-8", errors="replace")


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


def _is_int_token(token: str) -> bool:
    stripped = token.strip()
    if not stripped:
        return False
    if stripped[0] == "-":
        return len(stripped) > 1 and stripped[1:].isdigit()
    return stripped.isdigit()


def parse_metax_hits(path: Path) -> dict[str, dict[int, float]]:
    """Map sequence id to taxid -> share from a Metax classification file.

    Accepts plain or gzip-compressed files in any of three tab-separated shapes:

    - Metax v2 ``<prefix>.classify.txt.gz`` / ``.classify.txt``: optional
      ``#`` metadata/header lines followed by five columns
      ``read_id``, ``taxid``, ``rank``, ``taxids``, ``shares`` where multiple
      taxids and shares are separated by ``;``.
    - Early Metax ``classify.txt``: ``read_name``, ``taxon_name``, ``taxid``,
      ``rank``, ... (weight 1.0).
    - Two-column ``seq_id\ttaxid`` tables emitted by SamovaR's Metax adapter
      (optional header row, weight 1.0).

    Taxids ``<= 0`` and zero-weight entries are dropped. Unclassified rows
    contribute an empty hit map.
    """
    text = _read_text_maybe_gzip(path)
    if text.strip() == "":
        raise ContractError([f"empty Metax output: {path}"])
    found: dict[str, dict[int, float]] = {}
    saw_data = False
    for line in text.splitlines():
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        parts = line.split("\t")
        if len(parts) < 2:
            raise ContractError([f"metax line has fewer than 2 columns: {line[:80]}"])
        if not saw_data and parts[0].strip().lower() in _METAX_HEADER_FIRST and not _is_int_token(parts[1]):
            continue
        saw_data = True
        seq_id = parts[0].strip()
        if not seq_id:
            raise ContractError([f"metax line has empty sequence id: {line[:80]}"])
        hits: dict[int, float] = {}
        if len(parts) >= 5 and _is_int_token(parts[1]):
            tax_tokens = [tok.strip() for tok in parts[3].split(";") if tok.strip()]
            share_tokens = [tok.strip() for tok in parts[4].split(";") if tok.strip()]
            if tax_tokens or share_tokens:
                if len(tax_tokens) != len(share_tokens):
                    raise ContractError([f"metax line has mismatched taxids and shares: {line[:80]}"])
                for tax_tok, share_tok in zip(tax_tokens, share_tokens):
                    if not _is_int_token(tax_tok):
                        raise ContractError([f"metax line has invalid taxid {tax_tok!r}: {line[:80]}"])
                    try:
                        share = float(share_tok)
                    except ValueError as exc:
                        raise ContractError([f"metax line has invalid share {share_tok!r}: {line[:80]}"]) from exc
                    if not math.isfinite(share) or share < 0.0:
                        raise ContractError([f"metax line has non-finite or negative share {share_tok!r}: {line[:80]}"])
                    tax_id = int(tax_tok)
                    if tax_id > 0 and share > 0.0:
                        hits[tax_id] = hits.get(tax_id, 0.0) + share
            else:
                tax_id = int(parts[1].strip())
                if tax_id > 0:
                    hits[tax_id] = 1.0
        elif _is_int_token(parts[1]):
            tax_id = int(parts[1].strip())
            if tax_id > 0:
                hits[tax_id] = 1.0
        elif len(parts) >= 3 and _is_int_token(parts[2]):
            tax_id = int(parts[2].strip())
            if tax_id > 0:
                hits[tax_id] = 1.0
        else:
            raise ContractError([f"metax line has invalid taxid column: {line[:80]}"])
        existing = found.get(seq_id)
        if existing is None:
            found[seq_id] = {tid: hits[tid] for tid in sorted(hits)}
        else:
            merged = dict(existing)
            for tid, weight in hits.items():
                merged[tid] = max(merged.get(tid, 0.0), weight)
            found[seq_id] = {tid: merged[tid] for tid in sorted(merged)}
    return found


def parse_metax_output(path: Path) -> dict[str, list[int]]:
    """Map sequence id to classified Metax taxids. Taxid 0 is dropped."""
    return {seq_id: sorted(hits) for seq_id, hits in parse_metax_hits(path).items()}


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


def colour_from_metax_file(cfa: CfaGraph, path: Path, *, operation: str = "merge") -> CfaGraph:
    """Paint ``metax`` colours from an existing Metax classification file."""
    return colour_from_calls(cfa, parse_metax_output(path), namespace="metax", operation=operation)


def _resolve_metax_db(db: Path) -> tuple[str, Path] | None:
    """Detect Metax database layout: ``("v2", path)`` or ``("v09", json_path)``.

    Metax 2.x writes ``metax_db.mxi`` / ``metax_db.tsv.gz`` into a directory.
    Metax 0.9.x (as pinned by SAMOVAR) uses ``metax_db.json`` (or ``*.json``),
    either passed directly or inside ``db``.
    """
    path = Path(db)
    if path.is_file():
        if path.name.endswith(".json"):
            return ("v09", path)
        if path.name.endswith((".tsv.gz", ".mxi")):
            return ("v2", path.parent)
        return None
    if not path.is_dir():
        return None
    if (path / "metax_db.mxi").is_file() or (path / "metax_db.tsv.gz").is_file():
        return ("v2", path)
    if (path / "metax_db.json").is_file():
        return ("v09", path / "metax_db.json")
    jsons = sorted(item for item in path.glob("*.json") if item.is_file())
    if jsons:
        return ("v09", jsons[0])
    return None


def metax_db_ready(db: Path) -> bool:
    """Return ``True`` when ``db`` is a Metax 2.x or 0.9.x database."""
    return _resolve_metax_db(db) is not None


def _has_nodes_dmp(directory: Path) -> bool:
    return (directory / "nodes.dmp").is_file() or (directory / "nodes.dmp.gz").is_file()


def _resolve_metax_dmp_dir(db: Path, dmp_dir: Path | None) -> Path | None:
    import os

    if dmp_dir is not None:
        resolved = Path(dmp_dir)
        if not resolved.is_dir() or not _has_nodes_dmp(resolved):
            raise ContractError([f"Metax taxonomy dump is missing nodes.dmp: {resolved}"])
        return resolved
    base = Path(db) if Path(db).is_dir() else Path(db).parent
    for candidate in (base / "taxdmp", base / "taxonomy", base):
        if candidate.is_dir() and _has_nodes_dmp(candidate):
            return candidate
    env_dmp = os.environ.get("METAX_DMP_DIR", "").strip()
    if env_dmp:
        cand = Path(env_dmp)
        if cand.is_dir() and _has_nodes_dmp(cand):
            return cand
    return None


def _metax_prefix(output: Path) -> Path:
    text = str(output)
    for suffix in (".classify.txt.gz", ".classify.txt"):
        if text.endswith(suffix):
            return Path(text[: -len(suffix)])
    return Path(output)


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


def run_metax(
    fasta: Path,
    db: Path,
    output: Path,
    *,
    dmp_dir: Path | None = None,
    threads: int = 4,
    sequencer: str = "Illumina",
) -> Path:
    """Classify ``fasta`` with Metax (2.x ``metax_db.mxi`` or 0.9.x ``metax_db.json``).

    ``metax`` must be on PATH. ``output`` may be either an output prefix or a
    target ``.classify.txt.gz`` / ``.classify.txt`` path; returns the written
    classification file.
    """
    program = shutil.which("metax")
    if program is None:
        raise ContractError(["metax is not on PATH"])
    resolved = _resolve_metax_db(db)
    if resolved is None:
        raise ContractError([f"Metax database is missing index files (metax_db.mxi or metax_db.json): {db}"])
    layout, db_target = resolved
    resolved_dmp = _resolve_metax_dmp_dir(db_target, dmp_dir)
    if layout == "v09" and resolved_dmp is None:
        raise ContractError([f"Metax 0.9.x requires a taxonomy dump (--dmp-dir with nodes.dmp) for {db_target}"])
    prefix = _metax_prefix(output)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    if layout == "v09":
        cmd = [
            program,
            "profile",
            "--db",
            str(db_target),
            "--dmp-dir",
            str(resolved_dmp),
            "--in-seq",
            str(fasta),
            "--sequencer",
            str(sequencer),
            "--outprefix",
            str(prefix),
            "--threads",
            str(threads),
        ]
    else:
        cmd = [
            program,
            "profile",
            "-d",
            str(db_target),
            *(["--dmp-dir", str(resolved_dmp)] if resolved_dmp is not None else []),
            "-i",
            str(fasta),
            "-o",
            str(prefix),
            "-s",
            str(sequencer),
            "-t",
            str(threads),
            "--save-classification",
            "--no-progress",
        ]
    completed = subprocess.run(cmd, check=False, capture_output=True, text=True)
    if completed.returncode != 0:
        raise ContractError([f"metax exited {completed.returncode}: {(completed.stderr or '').strip()}"])
    for candidate in (Path(f"{prefix}.classify.txt.gz"), Path(f"{prefix}.classify.txt")):
        if candidate.is_file() and candidate.stat().st_size > 0:
            return candidate
    raise ContractError([f"metax wrote no classification output: {prefix}.classify.txt.gz"])


def _colour_from_hits_weighted(
    cfa: CfaGraph,
    hits: Mapping[str, Mapping[int, float]],
    *,
    namespace: str,
    operation: str = "merge",
) -> CfaGraph:
    calls = {seq_id: sorted(values) for seq_id, values in hits.items()}
    painted = colour_from_calls(cfa, calls, namespace=namespace, operation=operation)
    color_of = {
        row["value"]: int(row["color_id"])
        for row in painted.colors or []
        if row.get("namespace") == namespace
    }
    kept = [dict(row) for row in painted.color_weights or [] if int(row["color_id"]) not in set(color_of.values())]
    rows: list[dict[str, str]] = []
    node_share: dict[str, dict[int, float]] = {}
    for row in painted.nodes:
        shares = dict(hits.get(row["node_id"], {}))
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


def colour_from_kraken2_file_weighted(cfa: CfaGraph, path: Path, *, operation: str = "merge") -> CfaGraph:
    """Paint ``kraken2`` colours and store each taxid's hitlist share as its weight.

    Node weights are the hitlist shares. An edge gets the smaller of the two
    endpoint shares for each taxid both endpoints carry.
    """
    return _colour_from_hits_weighted(cfa, parse_kraken2_hits(path), namespace="kraken2", operation=operation)


def colour_from_metax_file_weighted(cfa: CfaGraph, path: Path, *, operation: str = "merge") -> CfaGraph:
    """Paint ``metax`` colours and store each taxid's Metax share as its weight.

    Node weights are the Metax per-read shares (1.0 when a format has no share
    column). An edge gets the smaller of the two endpoint shares for each taxid
    both endpoints carry.
    """
    return _colour_from_hits_weighted(cfa, parse_metax_hits(path), namespace="metax", operation=operation)
