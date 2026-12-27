"""Contract 4 functional annotation colouring via DIAMOND blastx (#303).

Protein search on short ~22 bp CFA nodes is biologically uninformative, so
this module compacts a CFA graph to Cdbg unitigs, runs DIAMOND ``blastx``
(or reads a precomputed DIAMOND ``--outfmt 6`` TSV), projects categorical
functional hit labels back onto CFA nodes via ``cdbg.mapping``, and stores
continuous alignment metrics (bitscore, percent identity) as numeric node
columns declared in ``metadata["features"]`` rather than discrete colours.

DIAMOND is discovered on ``PATH`` via ``shutil.which("diamond")`` and is not
bundled in ``environment.yml``. When unavailable, the colouring reports
``available=False`` and raises :class:`ContractError` if invoked directly.
"""

from __future__ import annotations

import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import Mapping

from metametro.contracts.colouring import paint_namespace
from metametro.converters.cfa_to_cdbg import cfa_to_cdbg
from metametro.errors import ContractError
from metametro.formats.cdbg.model import Cdbg
from metametro.formats.cfa.model import CfaGraph


@dataclass(frozen=True)
class DiamondHit:
    """Best functional hit for one query sequence from DIAMOND outfmt 6."""

    query_id: str
    subject_id: str
    pident: float
    evalue: float
    bitscore: float


def diamond_available() -> bool:
    """Return True when the ``diamond`` binary is found on ``PATH``."""
    return shutil.which("diamond") is not None


def write_unitig_fasta(cdbg: Cdbg, fasta_path: Path) -> Path:
    """Write Cdbg unitig sequences to ``fasta_path`` in deterministic order."""
    fasta_path.parent.mkdir(parents=True, exist_ok=True)
    lines: list[str] = []
    for unitig in cdbg.unitigs:
        lines.append(f">{unitig.unitig_id}\n{unitig.sequence}\n")
    fasta_path.write_text("".join(lines), encoding="utf-8")
    return fasta_path


def parse_diamond_outfmt6(
    tsv_path: Path,
    *,
    max_evalue: float = 1e-5,
    min_pident: float = 30.0,
) -> dict[str, DiamondHit]:
    """Parse standard 12-column DIAMOND ``--outfmt 6`` output, keeping the best hit per query.

    Columns: ``qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore``.
    """
    if not tsv_path.exists():
        raise ContractError([f"DIAMOND results file not found: {tsv_path}"])
    best: dict[str, DiamondHit] = {}
    for lineno, raw in enumerate(tsv_path.read_text(encoding="utf-8").splitlines(), start=1):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split("\t")
        if len(parts) < 12:
            raise ContractError(
                [f"DIAMOND outfmt 6 line {lineno} has {len(parts)} columns, expected >= 12"]
            )
        qseqid = parts[0]
        sseqid = parts[1]
        try:
            pident = float(parts[2])
            evalue = float(parts[10])
            bitscore = float(parts[11])
        except ValueError as exc:
            raise ContractError([f"Invalid numeric field on DIAMOND line {lineno}: {exc}"]) from exc
        if evalue > max_evalue or pident < min_pident:
            continue
        hit = DiamondHit(
            query_id=qseqid,
            subject_id=sseqid,
            pident=pident,
            evalue=evalue,
            bitscore=bitscore,
        )
        prev = best.get(qseqid)
        if prev is None or (hit.bitscore, -hit.evalue, hit.pident, hit.subject_id) > (
            prev.bitscore,
            -prev.evalue,
            prev.pident,
            prev.subject_id,
        ):
            best[qseqid] = hit
    return best


def run_diamond_blastx(
    fasta_path: Path,
    db_path: Path,
    out_tsv: Path,
    *,
    max_evalue: float = 1e-5,
    threads: int = 1,
) -> Path:
    """Run ``diamond blastx`` against ``db_path`` and write 12-column outfmt 6 TSV."""
    binary = shutil.which("diamond")
    if binary is None:
        raise ContractError(
            ["diamond executable not found on PATH; install DIAMOND or supply functional_hits_tsv"]
        )
    if not db_path.exists():
        raise ContractError([f"DIAMOND database not found: {db_path}"])
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    cmd = [
        binary,
        "blastx",
        "--query",
        str(fasta_path),
        "--db",
        str(db_path),
        "--out",
        str(out_tsv),
        "--outfmt",
        "6",
        "--max-target-seqs",
        "1",
        "--evalue",
        str(max_evalue),
        "--threads",
        str(threads),
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        raise ContractError([f"diamond blastx failed (exit {proc.returncode}): {proc.stderr.strip()}"])
    return out_tsv


def _project_unitig_hits_to_cfa(
    cdbg: Cdbg,
    hits: Mapping[str, DiamondHit],
) -> tuple[dict[str, str], dict[str, float], dict[str, float]]:
    """Project unitig-level DIAMOND hits onto CFA node ids via ``cdbg.mapping``."""
    node_labels: dict[str, str] = {}
    node_bitscores: dict[str, float] = {}
    node_pidents: dict[str, float] = {}
    for row in cdbg.mapping:
        hit = hits.get(row.unitig_id)
        if hit is None:
            continue
        node_labels[row.cfa_node_id] = hit.subject_id
        node_bitscores[row.cfa_node_id] = hit.bitscore
        node_pidents[row.cfa_node_id] = hit.pident
    return node_labels, node_bitscores, node_pidents


def colour_by_functional_annotation(
    graph: CfaGraph,
    *,
    hits_tsv: Path | None = None,
    diamond_db: Path | None = None,
    work_dir: Path | None = None,
    max_evalue: float = 1e-5,
    min_pident: float = 30.0,
    namespace: str = "functional",
) -> CfaGraph:
    """Colour CFA nodes by DIAMOND functional annotations projected from Cdbg unitigs.

    Either ``hits_tsv`` (precomputed DIAMOND ``--outfmt 6`` results keyed by
    Cdbg ``unitig_id`` or CFA ``node_id``) or ``(diamond_db, work_dir)`` with
    ``diamond`` on ``PATH`` must be provided.
    """
    cdbg = cfa_to_cdbg(graph)
    if hits_tsv is not None:
        resolved_tsv = Path(hits_tsv)
    else:
        if diamond_db is None or work_dir is None:
            raise ContractError(
                ["functional colouring requires either hits_tsv or both diamond_db and work_dir"]
            )
        func_dir = Path(work_dir) / "functional"
        fasta_path = write_unitig_fasta(cdbg, func_dir / "unitigs.fasta")
        resolved_tsv = run_diamond_blastx(
            fasta_path,
            Path(diamond_db),
            func_dir / "diamond_hits.tsv",
            max_evalue=max_evalue,
        )

    hits = parse_diamond_outfmt6(resolved_tsv, max_evalue=max_evalue, min_pident=min_pident)
    node_labels, node_bitscores, node_pidents = _project_unitig_hits_to_cfa(cdbg, hits)
    # Also allow direct CFA node_id hits when a precomputed TSV targets nodes directly.
    for node in graph.nodes:
        nid = str(node["node_id"])
        if nid not in node_labels and nid in hits:
            hit = hits[nid]
            node_labels[nid] = hit.subject_id
            node_bitscores[nid] = hit.bitscore
            node_pidents[nid] = hit.pident

    coloured = paint_namespace(graph, namespace=namespace, node_values={nid: [val] for nid, val in node_labels.items()})
    for col in ("functional_bitscore", "functional_pident"):
        if col not in coloured.node_header:
            coloured.node_header.append(col)
    for row in coloured.nodes:
        nid = str(row["node_id"])
        row["functional_bitscore"] = f"{node_bitscores.get(nid, 0.0):.3f}"
        row["functional_pident"] = f"{node_pidents.get(nid, 0.0):.2f}"
    features = dict(coloured.metadata.get("features") or {})
    features.setdefault("functional_bitscore", {"dtype": "float32", "source": "diamond_blastx"})
    features.setdefault("functional_pident", {"dtype": "float32", "source": "diamond_blastx"})
    coloured.metadata["features"] = features
    return coloured
