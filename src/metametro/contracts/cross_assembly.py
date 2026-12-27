"""Assembly-on-assembly alignment, gradient colouring, augmentation, and provenance (#307, #317, #302, #204, #333).

This module implements:
- ``#307``: :func:`parse_paf`, :func:`align_evidence`, :func:`node_coverage_intervals`,
  :func:`evidence_chains`, :func:`secondary_alignments`, :func:`unaligned_evidence_segments`.
- ``#317``: :func:`colour_by_evidence_assembly` and :func:`colour_by_evidence_assembly_with_bridges`
  (Contract 4b: topology-preserving gradient, merge-signal colouring, gap-tolerant edge confirmation,
  ``evidence_span_count``, and bridge candidates).
- ``#302``: :func:`augment_cfa` (Contract 3a: topology-extending augmentation adding uncovered
  evidence nodes, insert nodes for large gaps, overlap-verified bridging edges, FASTG/GFA evidence
  edges, ``source_id``, ``supporting_contigs``, and full Contract 3a provenance in ``metadata["source"]``).
- ``#204``: :func:`paint_assembly_source` (``assembly_source`` on nodes and edges reading ``color_set``)
  and :func:`render_cross_assembly_dot` (Graphviz DOT visualization styled by ``assembly_source``).
- ``#333``: :func:`colour_and_augment_by_assembly` (end-to-end orchestration returning both
  coloured base and augmented graphs in :class:`CrossAssemblyResult`).
"""

from __future__ import annotations

import copy
import hashlib
import shutil
import statistics
import subprocess
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Mapping, Sequence

from metametro.contracts.assembly import _fasta_records
from metametro.contracts.colouring import paint_namespace
from metametro.errors import ContractError
from metametro.formats.cfa.io import dump_cfa
from metametro.formats.cfa.model import CfaGraph
from metametro.formats.cfa.validator import parse_color_set

_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def _revcomp(seq: str) -> str:
    return seq.translate(_COMPLEMENT)[::-1]


def _rc_orientation(orient: str) -> str:
    if len(orient) != 2 or orient[0] not in ("+", "-") or orient[1] not in ("+", "-"):
        return orient
    flip = {"+": "-", "-": "+"}
    return f"{flip[orient[1]]}{flip[orient[0]]}"


def _derive_evidence_graph_id(
    evidence_seqs: Mapping[str, str],
    evidence_graph: CfaGraph | None = None,
) -> str:
    if evidence_graph is not None:
        gid = str(evidence_graph.metadata.get("graph_id") or "").strip()
        if gid:
            return gid
    h = hashlib.sha256()
    for ev_id in sorted(evidence_seqs):
        h.update(ev_id.encode("utf-8"))
        h.update(b"\t")
        h.update(evidence_seqs[ev_id].upper().encode("utf-8"))
        h.update(b"\n")
    return f"ev_{h.hexdigest()[:12]}"


@dataclass(frozen=True)
class AlignmentRecord:
    """Normalized alignment of one evidence contig onto one base CFA node."""

    evidence_id: str
    evidence_len: int
    qstart: int
    qend: int
    node_id: str
    node_len: int
    tstart: int
    tend: int
    strand: str
    identity: float
    mapq: int
    is_primary: bool


@dataclass(frozen=True)
class ChainLink:
    """One ordered base-node hit along an evidence contig chain."""

    node_id: str
    strand: str
    qstart: int
    qend: int
    tstart: int
    tend: int
    identity: float
    gap_to_next: int | None
    transition_orientation: str | None
    overlap_to_next: int = 0


@dataclass(frozen=True)
class UnalignedSegment:
    """Uncovered interval of an evidence contig eligible to become a new CFA node."""

    evidence_id: str
    start: int
    end: int
    sequence: str


@dataclass(frozen=True)
class BridgeCandidate:
    """Candidate bridge between two base nodes supported by one or more evidence contigs."""

    source: str
    target: str
    orientation: str
    span_count: int
    supporting_contigs: tuple[str, ...]
    median_gap: int
    gaps: tuple[int, ...]
    evidence_intervals: tuple[tuple[str, int, int], ...]


@dataclass(frozen=True)
class AlignmentTable:
    """Deterministic collection of evidence-to-base alignments with provenance."""

    records: tuple[AlignmentRecord, ...]
    metadata: dict[str, Any] = field(default_factory=dict)


@dataclass(frozen=True)
class CrossAssemblyResult:
    """End-to-end result carrying both topology-preserving coloured base and augmented CFA."""

    coloured: CfaGraph
    augmented: CfaGraph
    bridges: tuple[BridgeCandidate, ...]
    alignment: AlignmentTable


def _merge_intervals(intervals: Sequence[tuple[int, int]]) -> tuple[tuple[int, int], ...]:
    """Merge overlapping and nested half-open ``[start, end)`` intervals."""
    valid = sorted((int(a), int(b)) for a, b in intervals if int(b) > int(a))
    if not valid:
        return ()
    merged: list[list[int]] = [[valid[0][0], valid[0][1]]]
    for start, end in valid[1:]:
        if start <= merged[-1][1]:
            if end > merged[-1][1]:
                merged[-1][1] = end
        else:
            merged.append([start, end])
    return tuple((a, b) for a, b in merged)


def parse_paf(
    path: Path,
    *,
    min_aligned_len: int = 0,
    min_identity: float = 0.0,
    min_mapq: int = 0,
) -> AlignmentTable:
    """Parse a minimap2 PAF file into a deterministic :class:`AlignmentTable`.

    Raises :class:`ContractError` if the file is missing or any non-empty line has fewer than 12 columns.
    """
    paf_path = Path(path)
    if not paf_path.exists():
        raise ContractError([f"PAF file not found: {paf_path}"])
    records: list[AlignmentRecord] = []
    for lineno, raw in enumerate(paf_path.read_text(encoding="utf-8").splitlines(), start=1):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        cols = line.split("\t")
        if len(cols) < 12:
            raise ContractError([f"Malformed PAF line {lineno}: expected >= 12 columns, got {len(cols)}"])
        try:
            evidence_id = cols[0]
            evidence_len = int(cols[1])
            qstart = int(cols[2])
            qend = int(cols[3])
            strand = cols[4]
            node_id = cols[5]
            node_len = int(cols[6])
            tstart = int(cols[7])
            tend = int(cols[8])
            nmatch = int(cols[9])
            block_len = int(cols[10])
            mapq = int(cols[11])
        except ValueError as exc:
            raise ContractError([f"Malformed numeric field on PAF line {lineno}: {exc}"]) from exc
        if strand not in ("+", "-"):
            raise ContractError([f"Invalid PAF strand {strand!r} on line {lineno}"])

        de_val: float | None = None
        is_primary = True
        for tag in cols[12:]:
            if tag.startswith("de:f:"):
                try:
                    de_val = float(tag[5:])
                except ValueError:
                    pass
            elif tag.startswith("tp:A:"):
                is_primary = tag[5:] == "P"

        if de_val is not None:
            identity = max(0.0, min(1.0, 1.0 - de_val))
        else:
            identity = (nmatch / block_len) if block_len > 0 else 0.0

        aligned_len = max(qend - qstart, tend - tstart)
        if aligned_len < min_aligned_len or identity < min_identity or mapq < min_mapq:
            continue
        records.append(
            AlignmentRecord(
                evidence_id=evidence_id,
                evidence_len=evidence_len,
                qstart=qstart,
                qend=qend,
                node_id=node_id,
                node_len=node_len,
                tstart=tstart,
                tend=tend,
                strand=strand,
                identity=identity,
                mapq=mapq,
                is_primary=is_primary,
            )
        )
    records.sort(
        key=lambda r: (
            r.evidence_id,
            r.qstart,
            r.qend,
            r.node_id,
            r.tstart,
            r.tend,
            r.strand,
            not r.is_primary,
        )
    )
    return AlignmentTable(
        records=tuple(records),
        metadata={
            "method": "paf",
            "paf_path": str(paf_path),
            "parameters": {
                "min_aligned_len": min_aligned_len,
                "min_identity": min_identity,
                "min_mapq": min_mapq,
            },
        },
    )


def _load_evidence_sequences(evidence: Path | Mapping[str, str]) -> dict[str, str]:
    if isinstance(evidence, Mapping):
        return {str(k): str(v).upper() for k, v in evidence.items()}
    ev_path = Path(evidence)
    if not ev_path.exists():
        raise ContractError([f"Evidence FASTA not found: {ev_path}"])
    return {name: seq.upper() for name, seq in _fasta_records(ev_path)}


def _align_kmer_containment(
    base: CfaGraph,
    evidence_seqs: Mapping[str, str],
    *,
    k: int = 15,
    min_aligned_len: int = 0,
) -> AlignmentTable:
    """Pure-Python deterministic exact k-mer containment aligner for toy/offline graphs.

    Explicitly tagged ``method="kmer_containment"``; never masquerades as minimap2.
    """
    records: list[AlignmentRecord] = []
    for ev_id in sorted(evidence_seqs):
        ev_seq = evidence_seqs[ev_id]
        ev_len = len(ev_seq)
        for node_id in sorted(base.sequences):
            node_seq = base.sequences[node_id].upper()
            node_len = len(node_seq)
            if node_len == 0 or ev_len == 0:
                continue
            eff_k = min(k, node_len, ev_len)
            if eff_k <= 0:
                continue
            for strand, oriented in (("+", node_seq), ("-", _revcomp(node_seq))):
                pos = ev_seq.find(oriented)
                if pos != -1:
                    if node_len >= min_aligned_len:
                        records.append(
                            AlignmentRecord(
                                evidence_id=ev_id,
                                evidence_len=ev_len,
                                qstart=pos,
                                qend=pos + node_len,
                                node_id=node_id,
                                node_len=node_len,
                                tstart=0,
                                tend=node_len,
                                strand=strand,
                                identity=1.0,
                                mapq=60,
                                is_primary=True,
                            )
                        )
                    continue
                pos_n = oriented.find(ev_seq)
                if pos_n != -1:
                    if ev_len >= min_aligned_len:
                        tstart = pos_n if strand == "+" else node_len - (pos_n + ev_len)
                        tend = tstart + ev_len
                        records.append(
                            AlignmentRecord(
                                evidence_id=ev_id,
                                evidence_len=ev_len,
                                qstart=0,
                                qend=ev_len,
                                node_id=node_id,
                                node_len=node_len,
                                tstart=tstart,
                                tend=tend,
                                strand=strand,
                                identity=1.0,
                                mapq=60,
                                is_primary=True,
                            )
                        )
                    continue
                seed_index: dict[str, list[int]] = {}
                for i in range(0, node_len - eff_k + 1):
                    seed_index.setdefault(oriented[i : i + eff_k], []).append(i)
                best_span: tuple[int, int, int, int] | None = None
                for qi in range(0, ev_len - eff_k + 1):
                    seed = ev_seq[qi : qi + eff_k]
                    if seed not in seed_index:
                        continue
                    for ti in seed_index[seed]:
                        ext = eff_k
                        while qi + ext < ev_len and ti + ext < node_len and ev_seq[qi + ext] == oriented[ti + ext]:
                            ext += 1
                        if best_span is None or ext > (best_span[1] - best_span[0]):
                            best_span = (qi, qi + ext, ti, ti + ext)
                if best_span is not None:
                    qs, qe, ots, ote = best_span
                    if (qe - qs) >= max(eff_k, min_aligned_len):
                        ts = ots if strand == "+" else node_len - ote
                        te = ote if strand == "+" else node_len - ots
                        records.append(
                            AlignmentRecord(
                                evidence_id=ev_id,
                                evidence_len=ev_len,
                                qstart=qs,
                                qend=qe,
                                node_id=node_id,
                                node_len=node_len,
                                tstart=ts,
                                tend=te,
                                strand=strand,
                                identity=1.0,
                                mapq=60,
                                is_primary=True,
                            )
                        )
    records.sort(
        key=lambda r: (
            r.evidence_id,
            r.qstart,
            r.qend,
            r.node_id,
            r.tstart,
            r.tend,
            r.strand,
        )
    )
    return AlignmentTable(
        records=tuple(records),
        metadata={
            "method": "kmer_containment",
            "parameters": {"k": k, "min_aligned_len": min_aligned_len},
        },
    )


def align_evidence(
    base: CfaGraph,
    evidence: Path | Mapping[str, str],
    *,
    backend: str = "minimap2",
    params: Mapping[str, Any] | None = None,
    work_dir: Path | None = None,
) -> AlignmentTable:
    """Align evidence assembly sequences onto ``base`` CFA node sequences.

    Does not mutate ``base``. Deterministic for fixed inputs and parameters.
    """
    cfg = dict(params or {})
    min_aligned_len = int(cfg.get("min_aligned_len", 0))
    min_identity = float(cfg.get("min_identity", 0.0))
    min_mapq = int(cfg.get("min_mapq", 0))

    if backend == "paf":
        paf_path = cfg.get("paf_path")
        if paf_path is None:
            raise ContractError(["backend='paf' requires params['paf_path']"])
        return parse_paf(
            Path(paf_path),
            min_aligned_len=min_aligned_len,
            min_identity=min_identity,
            min_mapq=min_mapq,
        )

    evidence_seqs = _load_evidence_sequences(evidence)
    if backend == "kmer_containment":
        return _align_kmer_containment(
            base,
            evidence_seqs,
            k=int(cfg.get("k", 15)),
            min_aligned_len=min_aligned_len,
        )

    if backend != "minimap2":
        raise ContractError([f"Unsupported alignment backend: {backend!r}"])

    binary = shutil.which("minimap2")
    if binary is None:
        raise ContractError(["minimap2 executable not found on PATH"])
    if work_dir is None:
        raise ContractError(["work_dir is required for backend='minimap2'"])

    out_dir = Path(work_dir) / "cross_assembly"
    out_dir.mkdir(parents=True, exist_ok=True)
    target_fa = out_dir / "base_nodes.fasta"
    target_fa.write_text(
        "".join(f">{nid}\n{base.sequences[nid]}\n" for nid in sorted(base.sequences)),
        encoding="utf-8",
    )
    query_fa = out_dir / "evidence.fasta"
    query_fa.write_text(
        "".join(f">{eid}\n{evidence_seqs[eid]}\n" for eid in sorted(evidence_seqs)),
        encoding="utf-8",
    )
    paf_out = out_dir / "evidence_on_base.paf"
    preset = str(cfg.get("preset", "asm20"))
    threads = int(cfg.get("threads", 1))
    cmd = [
        binary,
        "-x",
        preset,
        "-c",
        "--secondary=yes",
        "-t",
        str(threads),
        str(target_fa),
        str(query_fa),
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        raise ContractError([f"minimap2 failed (exit {proc.returncode}): {proc.stderr.strip()}"])
    paf_out.write_text(proc.stdout, encoding="utf-8")

    ver_proc = subprocess.run([binary, "--version"], capture_output=True, text=True)
    mm2_ver = ver_proc.stdout.strip() if ver_proc.returncode == 0 else "unknown"
    table = parse_paf(
        paf_out,
        min_aligned_len=min_aligned_len,
        min_identity=min_identity,
        min_mapq=min_mapq,
    )
    meta = dict(table.metadata)
    meta.update(
        {
            "method": "minimap2",
            "tool_versions": {"minimap2": mm2_ver},
            "parameters": {
                "preset": preset,
                "threads": threads,
                "min_aligned_len": min_aligned_len,
                "min_identity": min_identity,
                "min_mapq": min_mapq,
            },
        }
    )
    return AlignmentTable(records=table.records, metadata=meta)


def secondary_alignments(table: AlignmentTable) -> tuple[AlignmentRecord, ...]:
    """Return secondary alignment records (``is_primary is False``) separately from primary chains (#307)."""
    return tuple(rec for rec in table.records if not rec.is_primary)


def node_coverage_intervals(
    table: AlignmentTable,
    *,
    primary_only: bool = True,
) -> dict[str, tuple[tuple[int, int], ...]]:
    """Return merged ``[tstart, tend)`` coverage intervals for each aligned base ``node_id``."""
    raw: dict[str, list[tuple[int, int]]] = {}
    for rec in table.records:
        if primary_only and not rec.is_primary:
            continue
        raw.setdefault(rec.node_id, []).append((rec.tstart, rec.tend))
    return {nid: _merge_intervals(ivs) for nid, ivs in sorted(raw.items())}


def evidence_chains(
    table: AlignmentTable,
    *,
    include_secondary: bool = False,
) -> dict[str, tuple[ChainLink, ...]]:
    """Order each evidence contig's primary hits along ``qstart`` with signed gaps and ``++/+-/-+/--`` orientations.

    Secondary hits (``is_primary=False``) are excluded by default so repeat hits never splice into
    a contig traversal (#307 B1). Strictly nested query hits are dropped from the linear traversal,
    while partially overlapping hits retain their negative ``gap_to_next`` and positive
    ``overlap_to_next = -gap_to_next`` (#307 B2).
    """
    grouped: dict[str, list[AlignmentRecord]] = {}
    for rec in table.records:
        if not include_secondary and not rec.is_primary:
            continue
        grouped.setdefault(rec.evidence_id, []).append(rec)
    chains: dict[str, tuple[ChainLink, ...]] = {}
    for ev_id in sorted(grouped):
        ordered_raw = sorted(
            grouped[ev_id],
            key=lambda r: (r.qstart, -(r.qend - r.qstart), r.qend, r.node_id),
        )
        ordered: list[AlignmentRecord] = []
        for rec in ordered_raw:
            if ordered and rec.qend <= ordered[-1].qend:
                continue
            ordered.append(rec)

        links: list[ChainLink] = []
        for idx, rec in enumerate(ordered):
            if idx + 1 < len(ordered):
                nxt = ordered[idx + 1]
                gap = nxt.qstart - rec.qend
                overlap = max(0, -gap)
                orient = f"{rec.strand}{nxt.strand}"
            else:
                gap = None
                overlap = 0
                orient = None
            links.append(
                ChainLink(
                    node_id=rec.node_id,
                    strand=rec.strand,
                    qstart=rec.qstart,
                    qend=rec.qend,
                    tstart=rec.tstart,
                    tend=rec.tend,
                    identity=rec.identity,
                    gap_to_next=gap,
                    transition_orientation=orient,
                    overlap_to_next=overlap,
                )
            )
        chains[ev_id] = tuple(links)
    return chains


def unaligned_evidence_segments(
    table: AlignmentTable,
    evidence: Path | Mapping[str, str],
    *,
    min_unaligned: int = 50,
    primary_only: bool = True,
) -> tuple[UnalignedSegment, ...]:
    """Return uncovered evidence contig segments of length ``>= min_unaligned``."""
    ev_seqs = _load_evidence_sequences(evidence)
    covered: dict[str, list[tuple[int, int]]] = {}
    for rec in table.records:
        if primary_only and not rec.is_primary:
            continue
        covered.setdefault(rec.evidence_id, []).append((rec.qstart, rec.qend))
    out: list[UnalignedSegment] = []
    for ev_id in sorted(ev_seqs):
        seq = ev_seqs[ev_id]
        ev_len = len(seq)
        merged = _merge_intervals(covered.get(ev_id, ()))
        cursor = 0
        for start, end in merged:
            if start - cursor >= min_unaligned:
                out.append(UnalignedSegment(ev_id, cursor, start, seq[cursor:start]))
            cursor = max(cursor, end)
        if ev_len - cursor >= min_unaligned:
            out.append(UnalignedSegment(ev_id, cursor, ev_len, seq[cursor:ev_len]))
    return tuple(out)


def _support_bin(cov_frac: float, thresholds: tuple[float, float] = (0.25, 0.75)) -> str:
    low_hi, mid_hi = thresholds
    if cov_frac <= 0.0:
        return "none"
    if cov_frac < low_hi:
        return "low"
    if cov_frac < mid_hi:
        return "mid"
    return "high"


def _parse_edge_overlap(erow: Mapping[str, Any]) -> int:
    raw = erow.get("overlap", 0)
    if raw is None or str(raw).strip() == "":
        return 0
    try:
        return int(float(str(raw).strip()))
    except ValueError:
        return 0


def bridge_candidates_from_chains(
    base: CfaGraph,
    alignment: AlignmentTable,
) -> list[BridgeCandidate]:
    """Extract candidate bridging transitions between base nodes lacking a compatible base edge (#317 B3)."""
    existing_edges: set[tuple[str, str, str]] = set()
    for erow in base.edges:
        src = str(erow["source"])
        dst = str(erow["target"])
        orient = str(erow.get("orientation") or "++")
        existing_edges.add((src, dst, orient))
        existing_edges.add((dst, src, _rc_orientation(orient)))

    chains = evidence_chains(alignment, include_secondary=False)
    grouped: dict[tuple[str, str, str], list[tuple[str, int, int, int]]] = {}
    for ev_id, chain in chains.items():
        for idx in range(len(chain) - 1):
            a = chain[idx]
            b = chain[idx + 1]
            if a.node_id == b.node_id or a.transition_orientation is None or a.gap_to_next is None:
                continue
            key = (a.node_id, b.node_id, a.transition_orientation)
            if key in existing_edges:
                continue
            grouped.setdefault(key, []).append((ev_id, a.gap_to_next, a.qend, b.qstart))

    candidates: list[BridgeCandidate] = []
    for key in sorted(grouped):
        src, dst, orient = key
        obs = grouped[key]
        contigs = tuple(sorted({ev_id for ev_id, _, _, _ in obs}))
        gaps = tuple(gap for _, gap, _, _ in obs)
        median_gap = int(round(statistics.median(gaps)))
        intervals = tuple((ev_id, qend, qstart) for ev_id, _, qend, qstart in obs)
        candidates.append(
            BridgeCandidate(
                source=src,
                target=dst,
                orientation=orient,
                span_count=len(obs),
                supporting_contigs=contigs,
                median_gap=median_gap,
                gaps=gaps,
                evidence_intervals=intervals,
            )
        )
    return candidates


def colour_by_evidence_assembly_with_bridges(
    base: CfaGraph,
    evidence: Path | Mapping[str, str] | None = None,
    *,
    alignment: AlignmentTable | None = None,
    backend: str = "minimap2",
    params: Mapping[str, Any] | None = None,
    work_dir: Path | None = None,
    bin_thresholds: tuple[float, float] = (0.25, 0.75),
    max_confirm_gap: int = 50,
) -> tuple[CfaGraph, list[BridgeCandidate]]:
    """Contract 4b (#317): colour ``base`` CFA and return ``(coloured_graph, bridge_candidates)``.

    Preserves topology, node ids, edge ids, and sequences unchanged.
    """
    if alignment is None:
        if evidence is None:
            raise ContractError(["colour_by_evidence_assembly requires alignment or evidence"])
        alignment = align_evidence(base, evidence, backend=backend, params=params, work_dir=work_dir)

    intervals = node_coverage_intervals(alignment, primary_only=True)
    chains = evidence_chains(alignment, include_secondary=False)

    node_records: dict[str, list[AlignmentRecord]] = {}
    for rec in alignment.records:
        if not rec.is_primary:
            continue
        node_records.setdefault(rec.node_id, []).append(rec)

    cov_fracs: dict[str, float] = {}
    identities: dict[str, float] = {}
    depths: dict[str, float] = {}
    contigs_by_node: dict[str, str] = {}
    support_labels: dict[str, list[str]] = {}

    for row in base.nodes:
        nid = str(row["node_id"])
        seq_len = len(base.sequences.get(nid, ""))
        ivs = intervals.get(nid, ())
        cov_bp = sum(b - a for a, b in ivs)
        cfrac = min(1.0, cov_bp / seq_len) if seq_len > 0 else 0.0
        recs = node_records.get(nid, [])
        if recs:
            w_id = sum(r.identity * max(1, r.tend - r.tstart) for r in recs) / sum(
                max(1, r.tend - r.tstart) for r in recs
            )
            depth = float(len(recs))
            ev_ids = ",".join(sorted({r.evidence_id for r in recs}))
        else:
            w_id = 0.0
            depth = 0.0
            ev_ids = ""
        cov_fracs[nid] = cfrac
        identities[nid] = w_id
        depths[nid] = depth
        contigs_by_node[nid] = ev_ids
        support_labels[nid] = [_support_bin(cfrac, bin_thresholds)]

    parent: dict[str, str] = {}

    def _find(x: str) -> str:
        while parent.get(x, x) != x:
            parent[x] = parent.get(parent[x], parent[x])
            x = parent[x]
        return x

    def _union(a: str, b: str) -> None:
        ra, rb = _find(a), _find(b)
        if ra != rb:
            if ra < rb:
                parent[rb] = ra
            else:
                parent[ra] = rb

    transition_obs: dict[tuple[str, str, str], list[tuple[str, int]]] = {}
    for ev_id, chain in chains.items():
        if len(chain) >= 2:
            for item in chain:
                parent.setdefault(item.node_id, item.node_id)
            for idx in range(len(chain) - 1):
                a = chain[idx]
                b = chain[idx + 1]
                _union(a.node_id, b.node_id)
                if a.transition_orientation is not None and a.gap_to_next is not None:
                    transition_obs.setdefault((a.node_id, b.node_id, a.transition_orientation), []).append(
                        (ev_id, a.gap_to_next)
                    )

    comp_members: dict[str, list[str]] = {}
    for nid in sorted(parent):
        comp_members.setdefault(_find(nid), []).append(nid)

    group_labels: dict[str, list[str]] = {}
    for g_idx, root in enumerate(sorted(comp_members), start=1):
        gname = f"group_{g_idx}"
        for nid in comp_members[root]:
            group_labels[nid] = [gname]

    edge_labels: dict[str, list[str]] = {}
    edge_span_counts: dict[str, int] = {}
    edge_supporting_contigs: dict[str, str] = {}
    for erow in base.edges:
        eid = str(erow["edge_id"])
        src = str(erow["source"])
        dst = str(erow["target"])
        orient = str(erow.get("orientation") or "++")
        ov = _parse_edge_overlap(erow)
        obs = list(transition_obs.get((src, dst, orient), ()))
        rc_key = (dst, src, _rc_orientation(orient))
        if rc_key != (src, dst, orient):
            obs.extend(transition_obs.get(rc_key, ()))
        matching = [(ev_id, gap) for ev_id, gap in obs if abs(gap + ov) <= max_confirm_gap]
        edge_span_counts[eid] = len(matching)
        edge_supporting_contigs[eid] = ",".join(sorted({ev_id for ev_id, _ in matching}))
        if matching:
            edge_labels[eid] = ["confirmed"]

    out = paint_namespace(base, namespace="evidence_support", node_values=support_labels)
    if group_labels:
        out = paint_namespace(out, namespace="evidence_group", node_values=group_labels)
    if edge_labels:
        out = paint_namespace(out, namespace="evidence_edge", node_values={}, edge_values=edge_labels)

    for col in ("evidence_cov_frac", "evidence_identity", "evidence_depth", "evidence_contigs"):
        if col not in out.node_header:
            out.node_header.append(col)
    for row in out.nodes:
        nid = str(row["node_id"])
        row["evidence_cov_frac"] = f"{cov_fracs[nid]:.6f}"
        row["evidence_identity"] = f"{identities[nid]:.6f}"
        row["evidence_depth"] = f"{depths[nid]:.3f}"
        row["evidence_contigs"] = contigs_by_node[nid]

    for ecol in ("evidence_span_count", "supporting_contigs"):
        if ecol not in out.edge_header:
            out.edge_header.append(ecol)
    for erow in out.edges:
        eid = str(erow["edge_id"])
        erow["evidence_span_count"] = str(edge_span_counts.get(eid, 0))
        erow["supporting_contigs"] = edge_supporting_contigs.get(eid, "")

    features = dict(out.metadata.get("features") or {})
    node_feats = dict(features.get("node") or {})
    node_feats["evidence_cov_frac"] = "float"
    node_feats["evidence_identity"] = "float"
    node_feats["evidence_depth"] = "float"
    node_feats["evidence_contigs"] = "str"
    edge_feats = dict(features.get("edge") or {})
    edge_feats["evidence_span_count"] = "int"
    edge_feats["supporting_contigs"] = "str"
    features["node"] = node_feats
    features["edge"] = edge_feats
    out.metadata["features"] = features

    candidates = bridge_candidates_from_chains(base, alignment)
    return out, candidates


def colour_by_evidence_assembly(
    base: CfaGraph,
    evidence: Path | Mapping[str, str] | None = None,
    *,
    alignment: AlignmentTable | None = None,
    backend: str = "minimap2",
    params: Mapping[str, Any] | None = None,
    work_dir: Path | None = None,
    bin_thresholds: tuple[float, float] = (0.25, 0.75),
    max_confirm_gap: int = 50,
) -> CfaGraph:
    """Contract 4b (#317): colour ``base`` CFA by evidence-assembly gradient and merge signal.

    Preserves topology, node ids, edge ids, and sequences unchanged.
    """
    coloured, _candidates = colour_by_evidence_assembly_with_bridges(
        base,
        evidence,
        alignment=alignment,
        backend=backend,
        params=params,
        work_dir=work_dir,
        bin_thresholds=bin_thresholds,
        max_confirm_gap=max_confirm_gap,
    )
    return coloured


def _verify_overlap_sequence(
    seq_a: str,
    strand_a: str,
    seq_b: str,
    strand_b: str,
    overlap: int,
    *,
    src_id: str,
    dst_id: str,
    max_mismatch_rate: float = 0.0,
) -> None:
    """Verify sequence agreement on an overlapping bridge junction (#302 B2)."""
    oriented_a = seq_a.upper() if strand_a == "+" else _revcomp(seq_a.upper())
    oriented_b = seq_b.upper() if strand_b == "+" else _revcomp(seq_b.upper())
    if overlap <= 0:
        return
    if overlap > len(oriented_a) or overlap > len(oriented_b):
        raise ContractError(
            [
                f"Conflicting overlap ({overlap} bp) exceeds node length between "
                f"{src_id}({strand_a}, {len(oriented_a)} bp) and {dst_id}({strand_b}, {len(oriented_b)} bp)"
            ]
        )
    tail = oriented_a[-overlap:]
    head = oriented_b[:overlap]
    mismatches = sum(1 for ca, cb in zip(tail, head) if ca != cb)
    rate = mismatches / overlap
    if rate > max_mismatch_rate:
        raise ContractError(
            [
                f"Conflicting overlap sequence ({overlap} bp, {mismatches} mismatches) between "
                f"{src_id}({strand_a}) and {dst_id}({strand_b})"
            ]
        )



def _default_row(header: Sequence[str], features: Mapping[str, Any]) -> dict[str, str]:
    """Build a schema-valid default row for newly added CFA nodes or edges (#1384)."""
    row: dict[str, str] = {}
    for col in header:
        dtype = str(features.get(col, ""))
        if dtype == "float":
            row[col] = "0.0"
        elif dtype == "int":
            row[col] = "0"
        elif dtype == "bool":
            row[col] = "false"
        elif dtype == "orientation":
            row[col] = "++"
        else:
            row[col] = ""
    return row


def augment_cfa(
    base: CfaGraph,
    evidence: Path | Mapping[str, str],
    *,
    alignment: AlignmentTable | None = None,
    backend: str = "minimap2",
    params: Mapping[str, Any] | None = None,
    work_dir: Path | None = None,
    min_unaligned: int = 50,
    min_span_count: int = 1,
    max_confirm_gap: int = 50,
    max_direct_gap: int = 50,
    max_overlap_mismatch_rate: float = 0.0,
    evidence_graph: CfaGraph | None = None,
    evidence_graph_id: str | None = None,
) -> CfaGraph:
    """Contract 3a (#302): build a new CFA keeping all ``base`` elements intact plus evidence-only nodes and bridges."""
    ev_seqs = _load_evidence_sequences(evidence)
    if alignment is None:
        alignment = align_evidence(base, ev_seqs, backend=backend, params=params, work_dir=work_dir)

    coloured_base, candidates = colour_by_evidence_assembly_with_bridges(
        base,
        ev_seqs,
        alignment=alignment,
        max_confirm_gap=max_confirm_gap,
    )
    out = copy.deepcopy(coloured_base)

    for ncol in ("origin", "source_id"):
        if ncol not in out.node_header:
            out.node_header.append(ncol)
    for ecol in ("origin", "evidence_span_count", "supporting_contigs"):
        if ecol not in out.edge_header:
            out.edge_header.append(ecol)

    aug_features = dict(out.metadata.get("features") or {})
    aug_node_feats = dict(aug_features.get("node") or {})
    aug_node_feats["origin"] = "str"
    aug_node_feats["source_id"] = "str"
    aug_edge_feats = dict(aug_features.get("edge") or {})
    aug_edge_feats["origin"] = "str"
    aug_edge_feats["evidence_span_count"] = "int"
    aug_edge_feats["supporting_contigs"] = "str"
    aug_features["node"] = aug_node_feats
    aug_features["edge"] = aug_edge_feats
    out.metadata["features"] = aug_features

    for row in out.nodes:
        nid = str(row["node_id"])
        existing_origin = str(row.get("origin") or "")
        if existing_origin not in ("evidence",):
            cfrac = float(row.get("evidence_cov_frac", 0.0) or 0.0)
            row["origin"] = "both" if cfrac > 0.0 else "base"
        if not str(row.get("source_id") or "").strip():
            row["source_id"] = nid

    existing_edges: set[tuple[str, str, str]] = set()
    for erow in out.edges:
        src = str(erow["source"])
        dst = str(erow["target"])
        orient = str(erow.get("orientation") or "++")
        existing_edges.add((src, dst, orient))
        existing_edges.add((dst, src, _rc_orientation(orient)))
        if not str(erow.get("origin") or "").strip():
            erow["origin"] = "base"
        if str(erow.get("evidence_span_count") or "").strip() == "":
            erow["evidence_span_count"] = "0"
        if "supporting_contigs" not in erow or erow["supporting_contigs"] is None:
            erow["supporting_contigs"] = ""

    existing_node_ids = {str(r["node_id"]) for r in out.nodes}
    existing_edge_ids = {str(r["edge_id"]) for r in out.edges}
    added_nodes = 0
    added_edges = 0
    bridged_edge_labels: dict[str, list[str]] = {}
    used_insert_intervals: set[tuple[str, int, int]] = set()

    def _next_edge_id(prefix: str, counter: int) -> tuple[str, int]:
        while f"{prefix}{counter}" in existing_edge_ids:
            counter += 1
        eid = f"{prefix}{counter}"
        existing_edge_ids.add(eid)
        return eid, counter + 1

    edge_counter = 1
    for cand in candidates:
        if cand.span_count < min_span_count:
            continue
        key = (cand.source, cand.target, cand.orientation)
        if key in existing_edges:
            continue
        contigs_str = ",".join(cand.supporting_contigs)
        if cand.median_gap < 0:
            ov = -cand.median_gap
            _verify_overlap_sequence(
                out.sequences[cand.source],
                cand.orientation[0],
                out.sequences[cand.target],
                cand.orientation[1],
                ov,
                src_id=cand.source,
                dst_id=cand.target,
                max_mismatch_rate=max_overlap_mismatch_rate,
            )
            eid, edge_counter = _next_edge_id("ev_bridge_", edge_counter)
            erow = _default_row(out.edge_header, aug_edge_feats)
            erow["edge_id"] = eid
            erow["source"] = cand.source
            erow["target"] = cand.target
            if "orientation" in erow:
                erow["orientation"] = cand.orientation
            if "overlap" in erow:
                erow["overlap"] = str(ov)
            erow["origin"] = "bridged"
            erow["evidence_span_count"] = str(cand.span_count)
            erow["supporting_contigs"] = contigs_str
            out.edges.append(erow)
            existing_edges.add(key)
            existing_edges.add((cand.target, cand.source, _rc_orientation(cand.orientation)))
            bridged_edge_labels[eid] = ["bridged"]
            added_edges += 1
        elif cand.median_gap > max_direct_gap:
            chosen: tuple[str, int, int] | None = None
            for ev_id, qend, qstart in sorted(cand.evidence_intervals):
                if ev_id in ev_seqs and qstart > qend and qstart <= len(ev_seqs[ev_id]):
                    chosen = (ev_id, qend, qstart)
                    break
            if chosen is not None:
                ev_id, ins_start, ins_end = chosen
                ins_seq = ev_seqs[ev_id][ins_start:ins_end]
                ins_id = f"ev_insert_{ev_id}_{ins_start}_{ins_end}"
                suffix = 1
                while ins_id in existing_node_ids:
                    ins_id = f"ev_insert_{ev_id}_{ins_start}_{ins_end}_{suffix}"
                    suffix += 1
                existing_node_ids.add(ins_id)
                used_insert_intervals.add((ev_id, ins_start, ins_end))
                out.sequences[ins_id] = ins_seq
                ins_row = _default_row(out.node_header, aug_node_feats)
                ins_row["node_id"] = ins_id
                if "length" in ins_row:
                    ins_row["length"] = str(len(ins_seq))
                ins_row["evidence_cov_frac"] = "1.000000"
                ins_row["evidence_identity"] = "1.000000"
                ins_row["evidence_depth"] = f"{float(cand.span_count):.3f}"
                ins_row["evidence_contigs"] = contigs_str
                ins_row["origin"] = "evidence"
                ins_row["source_id"] = f"{ev_id}:{ins_start}-{ins_end}"
                out.nodes.append(ins_row)
                added_nodes += 1

                for e_src, e_dst, e_orient in (
                    (cand.source, ins_id, f"{cand.orientation[0]}+"),
                    (ins_id, cand.target, f"+{cand.orientation[1]}"),
                ):
                    eid, edge_counter = _next_edge_id("ev_bridge_", edge_counter)
                    erow = _default_row(out.edge_header, aug_edge_feats)
                    erow["edge_id"] = eid
                    erow["source"] = e_src
                    erow["target"] = e_dst
                    if "orientation" in erow:
                        erow["orientation"] = e_orient
                    if "overlap" in erow:
                        erow["overlap"] = "0"
                    erow["origin"] = "bridged"
                    erow["evidence_span_count"] = str(cand.span_count)
                    erow["supporting_contigs"] = contigs_str
                    out.edges.append(erow)
                    existing_edges.add((e_src, e_dst, e_orient))
                    existing_edges.add((e_dst, e_src, _rc_orientation(e_orient)))
                    bridged_edge_labels[eid] = ["bridged"]
                    added_edges += 1
            else:
                eid, edge_counter = _next_edge_id("ev_bridge_", edge_counter)
                erow = _default_row(out.edge_header, aug_edge_feats)
                erow["edge_id"] = eid
                erow["source"] = cand.source
                erow["target"] = cand.target
                if "orientation" in erow:
                    erow["orientation"] = cand.orientation
                if "overlap" in erow:
                    erow["overlap"] = "0"
                erow["origin"] = "bridged"
                erow["evidence_span_count"] = str(cand.span_count)
                erow["supporting_contigs"] = contigs_str
                out.edges.append(erow)
                existing_edges.add(key)
                bridged_edge_labels[eid] = ["bridged"]
                added_edges += 1
        else:
            eid, edge_counter = _next_edge_id("ev_bridge_", edge_counter)
            erow = _default_row(out.edge_header, aug_edge_feats)
            erow["edge_id"] = eid
            erow["source"] = cand.source
            erow["target"] = cand.target
            if "orientation" in erow:
                erow["orientation"] = cand.orientation
            if "overlap" in erow:
                erow["overlap"] = "0"
            erow["origin"] = "bridged"
            erow["evidence_span_count"] = str(cand.span_count)
            erow["supporting_contigs"] = contigs_str
            out.edges.append(erow)
            existing_edges.add(key)
            existing_edges.add((cand.target, cand.source, _rc_orientation(cand.orientation)))
            bridged_edge_labels[eid] = ["bridged"]
            added_edges += 1

    unaligned = unaligned_evidence_segments(alignment, ev_seqs, min_unaligned=min_unaligned, primary_only=True)
    ev_contig_to_nodes: dict[str, list[str]] = {}
    for seg in unaligned:
        if (seg.evidence_id, seg.start, seg.end) in used_insert_intervals:
            continue
        new_id = f"ev_{seg.evidence_id}_{seg.start}_{seg.end}"
        if new_id in existing_node_ids:
            ev_contig_to_nodes.setdefault(seg.evidence_id, []).append(new_id)
            continue
        existing_node_ids.add(new_id)
        out.sequences[new_id] = seg.sequence
        new_row = _default_row(out.node_header, aug_node_feats)
        new_row["node_id"] = new_id
        if "length" in new_row:
            new_row["length"] = str(len(seg.sequence))
        new_row["evidence_cov_frac"] = "1.000000"
        new_row["evidence_identity"] = "1.000000"
        new_row["evidence_depth"] = "1.000"
        new_row["evidence_contigs"] = seg.evidence_id
        new_row["origin"] = "evidence"
        if seg.start == 0 and seg.end == len(ev_seqs.get(seg.evidence_id, "")):
            new_row["source_id"] = seg.evidence_id
        else:
            new_row["source_id"] = f"{seg.evidence_id}:{seg.start}-{seg.end}"
        out.nodes.append(new_row)
        ev_contig_to_nodes.setdefault(seg.evidence_id, []).append(new_id)
        added_nodes += 1

    ambiguous_evidence_edges: list[str] = []
    if evidence_graph is not None:
        ev_node_alias: dict[str, list[str]] = {}
        for erow_n in evidence_graph.nodes:
            gnid = str(erow_n["node_id"])
            gsid = str(erow_n.get("source_id") or "")
            mapped = ev_contig_to_nodes.get(gnid) or (ev_contig_to_nodes.get(gsid) if gsid else None)
            if mapped:
                ev_node_alias[gnid] = mapped
        ev_edge_counter = 1
        for gerow in evidence_graph.edges:
            gsrc = str(gerow["source"])
            gdst = str(gerow["target"])
            gorient = str(gerow.get("orientation") or "++")
            src_matches = ev_node_alias.get(gsrc, [])
            dst_matches = ev_node_alias.get(gdst, [])
            if not src_matches or not dst_matches:
                continue
            if len(src_matches) > 1 or len(dst_matches) > 1:
                ambiguous_evidence_edges.append(f"{gsrc}->{gdst}({gorient})")
                continue
            msrc, mdst = src_matches[0], dst_matches[0]
            if (msrc, mdst, gorient) in existing_edges:
                continue
            eid, ev_edge_counter = _next_edge_id("ev_graph_", ev_edge_counter)
            erow = _default_row(out.edge_header, aug_edge_feats)
            erow["edge_id"] = eid
            erow["source"] = msrc
            erow["target"] = mdst
            if "orientation" in erow:
                erow["orientation"] = gorient
            if "overlap" in erow:
                erow["overlap"] = str(_parse_edge_overlap(gerow))
            erow["origin"] = "evidence"
            erow["evidence_span_count"] = "1"
            erow["supporting_contigs"] = f"{gsrc},{gdst}"
            out.edges.append(erow)
            existing_edges.add((msrc, mdst, gorient))
            existing_edges.add((mdst, msrc, _rc_orientation(gorient)))
            added_edges += 1

    if bridged_edge_labels:
        out = paint_namespace(out, namespace="evidence_edge", node_values={}, edge_values=bridged_edge_labels)

    base_graph_id = str(base.metadata.get("graph_id", "base"))
    resolved_ev_gid = evidence_graph_id or _derive_evidence_graph_id(ev_seqs, evidence_graph)
    out.metadata["graph_id"] = f"{base_graph_id}__augmented__{resolved_ev_gid}"
    params_dict = {
        **(alignment.metadata.get("parameters") or {}),
        "min_unaligned": min_unaligned,
        "min_span_count": min_span_count,
        "max_confirm_gap": max_confirm_gap,
        "max_direct_gap": max_direct_gap,
    }
    source_meta: dict[str, Any] = {
        "contract": "augment_cfa",
        "contract_version": "1.0",
        "parent_graph_id": base_graph_id,
        "base_graph_id": base_graph_id,
        "evidence_graph_id": resolved_ev_gid,
        "added_assemblies": [
            {
                "graph_id": resolved_ev_gid,
                "method": alignment.metadata.get("method", backend),
                "tool_versions": alignment.metadata.get("tool_versions", {}),
                "parameters": params_dict,
            }
        ],
        "method": alignment.metadata.get("method", backend),
        "tool_versions": alignment.metadata.get("tool_versions", {}),
        "parameters": params_dict,
        "added_nodes": added_nodes,
        "added_edges": added_edges,
    }
    if ambiguous_evidence_edges:
        source_meta["ambiguous_evidence_edges"] = ambiguous_evidence_edges
    out.metadata["source"] = source_meta
    return out


def paint_assembly_source(
    graph: CfaGraph,
    *,
    base_label: str = "ont",
    evidence_label: str = "illumina",
) -> CfaGraph:
    """Contract 4b (#204): paint ``assembly_source`` on every node and edge (base / evidence / both)."""
    node_values: dict[str, list[str]] = {}
    for row in graph.nodes:
        nid = str(row["node_id"])
        origin = str(row.get("origin") or "")
        cfrac = float(row.get("evidence_cov_frac", 0.0) or 0.0)
        if origin == "evidence":
            node_values[nid] = [evidence_label]
        elif origin == "both" or cfrac > 0.0:
            node_values[nid] = ["both"]
        else:
            node_values[nid] = [base_label]

    confirmed_cids = {
        int(c["color_id"])
        for c in (graph.colors or [])
        if c["namespace"] == "evidence_edge" and c["value"] == "confirmed"
    }
    confirmed_eids = {
        str(erow["edge_id"])
        for erow in graph.edges
        if confirmed_cids.intersection(parse_color_set(str(erow.get("color_set", ""))))
    }
    edge_values: dict[str, list[str]] = {}
    for erow in graph.edges:
        eid = str(erow["edge_id"])
        origin = str(erow.get("origin") or "")
        if origin in ("evidence", "bridged"):
            edge_values[eid] = [evidence_label]
        elif origin == "both" or eid in confirmed_eids:
            edge_values[eid] = ["both"]
        else:
            edge_values[eid] = [base_label]

    return paint_namespace(graph, namespace="assembly_source", node_values=node_values, edge_values=edge_values)


def render_cross_assembly_dot(graph: CfaGraph) -> str:
    """Render an augmented/coloured CFA as Graphviz DOT styled by ``assembly_source`` and ``evidence_cov_frac`` (#204)."""
    palette = {"ont": "#4C78A8", "base": "#4C78A8", "illumina": "#F58518", "evidence": "#F58518", "both": "#54A24B"}
    cid_to_src = {
        int(c["color_id"]): str(c["value"])
        for c in (graph.colors or [])
        if c["namespace"] == "assembly_source"
    }
    lines = ["digraph cross_assembly {", '  node [shape=box, style=filled, fontname="Helvetica"];']
    for row in graph.nodes:
        nid = str(row["node_id"])
        cids = parse_color_set(str(row.get("color_set", "")))
        src = next((cid_to_src[c] for c in cids if c in cid_to_src), str(row.get("origin") or "base"))
        cfrac = float(row.get("evidence_cov_frac", 0.0) or 0.0)
        color = palette.get(src, "#999999")
        lines.append(
            f'  "{nid}" [label="{nid}\\n{src} ({cfrac:.2f})", fillcolor="{color}"];'
        )
    for erow in graph.edges:
        src = str(erow["source"])
        dst = str(erow["target"])
        cids = parse_color_set(str(erow.get("color_set", "")))
        esrc = next((cid_to_src[c] for c in cids if c in cid_to_src), str(erow.get("origin") or "base"))
        ecolor = palette.get(esrc, "#666666")
        origin = str(erow.get("origin") or "base")
        if origin in ("bridged", "evidence") or esrc == "illumina":
            style = "dashed"
        elif esrc == "both":
            style = "bold"
        else:
            style = "solid"
        lines.append(f'  "{src}" -> "{dst}" [label="{esrc}", color="{ecolor}", style={style}];')
    lines.append("}")
    return "\n".join(lines) + "\n"


def colour_and_augment_by_assembly(
    base: CfaGraph,
    evidence: Path | Mapping[str, str],
    *,
    backend: str = "minimap2",
    params: Mapping[str, Any] | None = None,
    work_dir: Path | None = None,
    min_unaligned: int = 50,
    min_span_count: int = 1,
    max_confirm_gap: int = 50,
    max_direct_gap: int = 50,
    max_overlap_mismatch_rate: float = 0.0,
    base_label: str = "ont",
    evidence_label: str = "illumina",
    evidence_graph: CfaGraph | None = None,
    evidence_graph_id: str | None = None,
    output_dir: Path | None = None,
    output_mode: str = "separate",
) -> CrossAssemblyResult:
    """End-to-end orchestration (#333): align -> gradient colour -> augment -> paint ``assembly_source``.

    Returns :class:`CrossAssemblyResult` containing both the topology-preserving coloured base graph
    and the augmented graph. When ``output_dir`` is given, writes CFA directories according to
    ``output_mode`` (``"separate"`` writes ``coloured_cfa/`` and ``augmented_cfa/``; ``"replace"``
    writes the augmented graph directly into ``output_dir``).
    """
    if output_mode not in ("separate", "replace"):
        raise ContractError([f"output_mode must be 'separate' or 'replace', got {output_mode!r}"])
    ev_seqs = _load_evidence_sequences(evidence)
    alignment = align_evidence(base, ev_seqs, backend=backend, params=params, work_dir=work_dir)
    coloured_raw, bridges = colour_by_evidence_assembly_with_bridges(
        base,
        ev_seqs,
        alignment=alignment,
        max_confirm_gap=max_confirm_gap,
    )
    coloured = paint_assembly_source(coloured_raw, base_label=base_label, evidence_label=evidence_label)
    augmented_raw = augment_cfa(
        base,
        ev_seqs,
        alignment=alignment,
        backend=backend,
        params=params,
        work_dir=work_dir,
        min_unaligned=min_unaligned,
        min_span_count=min_span_count,
        max_confirm_gap=max_confirm_gap,
        max_direct_gap=max_direct_gap,
        max_overlap_mismatch_rate=max_overlap_mismatch_rate,
        evidence_graph=evidence_graph,
        evidence_graph_id=evidence_graph_id,
    )
    augmented = paint_assembly_source(augmented_raw, base_label=base_label, evidence_label=evidence_label)

    if output_dir is not None:
        out_path = Path(output_dir)
        out_path.mkdir(parents=True, exist_ok=True)
        if output_mode == "separate":
            dump_cfa(coloured, out_path / "coloured_cfa")
            dump_cfa(augmented, out_path / "augmented_cfa")
        else:
            dump_cfa(augmented, out_path)

    return CrossAssemblyResult(
        coloured=coloured,
        augmented=augmented,
        bridges=tuple(bridges),
        alignment=alignment,
    )
