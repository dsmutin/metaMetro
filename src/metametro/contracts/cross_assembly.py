"""Assembly-on-assembly alignment, gradient colouring, augmentation, and provenance (#307, #317, #302, #204, #333).

This module implements:
- ``#307``: :func:`parse_paf`, :func:`align_evidence`, :func:`node_coverage_intervals`,
  :func:`evidence_chains`, :func:`unaligned_evidence_segments`.
- ``#317``: :func:`colour_by_evidence_assembly` (Contract 4b: topology-preserving gradient
  and merge-signal colouring in ``evidence_support``, ``evidence_group``, ``evidence_edge``).
- ``#302``: :func:`augment_cfa` (Contract 3a: topology-extending augmentation adding uncovered
  evidence nodes and bridging edges with provenance in ``metadata["source"]``).
- ``#204``: :func:`paint_assembly_source` (``assembly_source`` on nodes and edges) and
  :func:`render_cross_assembly_dot` (Graphviz DOT visualization with origin + gradient).
- ``#333``: :func:`colour_and_augment_by_assembly` (end-to-end orchestration).
"""

from __future__ import annotations

import copy
import shutil
import subprocess
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Mapping, Sequence

from metametro.contracts.assembly import _fasta_records
from metametro.contracts.colouring import paint_namespace
from metametro.errors import ContractError
from metametro.formats.cfa.model import CfaGraph

_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def _revcomp(seq: str) -> str:
    return seq.translate(_COMPLEMENT)[::-1]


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


@dataclass(frozen=True)
class UnalignedSegment:
    """Uncovered interval of an evidence contig eligible to become a new CFA node."""

    evidence_id: str
    start: int
    end: int
    sequence: str


@dataclass(frozen=True)
class AlignmentTable:
    """Deterministic collection of evidence-to-base alignments with provenance."""

    records: tuple[AlignmentRecord, ...]
    metadata: dict[str, Any] = field(default_factory=dict)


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
                # Direct full-node containment inside evidence contig (common for Flye short nodes)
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
                # Direct full-evidence containment inside a longer base node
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
                # Exact k-mer seed extension for partial overlaps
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


def node_coverage_intervals(table: AlignmentTable) -> dict[str, tuple[tuple[int, int], ...]]:
    """Return merged ``[tstart, tend)`` coverage intervals for each aligned base ``node_id``."""
    raw: dict[str, list[tuple[int, int]]] = {}
    for rec in table.records:
        raw.setdefault(rec.node_id, []).append((rec.tstart, rec.tend))
    return {nid: _merge_intervals(ivs) for nid, ivs in sorted(raw.items())}


def evidence_chains(table: AlignmentTable) -> dict[str, tuple[ChainLink, ...]]:
    """Order each evidence contig's hits along ``qstart`` with inter-hit gaps and ``++/+-/-+/--`` orientations."""
    grouped: dict[str, list[AlignmentRecord]] = {}
    for rec in table.records:
        grouped.setdefault(rec.evidence_id, []).append(rec)
    chains: dict[str, tuple[ChainLink, ...]] = {}
    for ev_id in sorted(grouped):
        ordered = sorted(grouped[ev_id], key=lambda r: (r.qstart, r.qend, r.node_id))
        links: list[ChainLink] = []
        for idx, rec in enumerate(ordered):
            if idx + 1 < len(ordered):
                nxt = ordered[idx + 1]
                gap = nxt.qstart - rec.qend
                orient = f"{rec.strand}{nxt.strand}"
            else:
                gap = None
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
                )
            )
        chains[ev_id] = tuple(links)
    return chains


def unaligned_evidence_segments(
    table: AlignmentTable,
    evidence: Path | Mapping[str, str],
    *,
    min_unaligned: int = 50,
) -> tuple[UnalignedSegment, ...]:
    """Return uncovered evidence contig segments of length ``>= min_unaligned``."""
    ev_seqs = _load_evidence_sequences(evidence)
    covered: dict[str, list[tuple[int, int]]] = {}
    for rec in table.records:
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


def colour_by_evidence_assembly(
    base: CfaGraph,
    evidence: Path | Mapping[str, str] | None = None,
    *,
    alignment: AlignmentTable | None = None,
    backend: str = "minimap2",
    params: Mapping[str, Any] | None = None,
    work_dir: Path | None = None,
    bin_thresholds: tuple[float, float] = (0.25, 0.75),
) -> CfaGraph:
    """Contract 4b (#317): colour ``base`` CFA by evidence-assembly gradient and merge signal.

    Preserves topology, node ids, edge ids, and sequences unchanged.
    """
    if alignment is None:
        if evidence is None:
            raise ContractError(["colour_by_evidence_assembly requires alignment or evidence"])
        alignment = align_evidence(base, evidence, backend=backend, params=params, work_dir=work_dir)

    intervals = node_coverage_intervals(alignment)
    chains = evidence_chains(alignment)

    # Aggregate per-node continuous metrics
    node_records: dict[str, list[AlignmentRecord]] = {}
    for rec in alignment.records:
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

    # Build merge-signal groups (connected components of base nodes chained by the same evidence contig)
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

    confirmed_transitions: set[tuple[str, str, str]] = set()
    for _ev_id, chain in chains.items():
        if len(chain) >= 2:
            for item in chain:
                parent.setdefault(item.node_id, item.node_id)
            for idx in range(len(chain) - 1):
                a = chain[idx]
                b = chain[idx + 1]
                _union(a.node_id, b.node_id)
                if a.transition_orientation is not None:
                    confirmed_transitions.add((a.node_id, b.node_id, a.transition_orientation))

    comp_members: dict[str, list[str]] = {}
    for nid in sorted(parent):
        comp_members.setdefault(_find(nid), []).append(nid)

    group_labels: dict[str, list[str]] = {}
    for g_idx, root in enumerate(sorted(comp_members), start=1):
        gname = f"group_{g_idx}"
        for nid in comp_members[root]:
            group_labels[nid] = [gname]

    # Mark existing base edges confirmed by evidence chains
    edge_labels: dict[str, list[str]] = {}
    for erow in base.edges:
        eid = str(erow["edge_id"])
        src = str(erow["source"])
        dst = str(erow["target"])
        orient = str(erow.get("orientation") or "++")
        if (src, dst, orient) in confirmed_transitions:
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

    features = dict(out.metadata.get("features") or {})
    node_feats = dict(features.get("node") or {})
    node_feats["evidence_cov_frac"] = "float"
    node_feats["evidence_identity"] = "float"
    node_feats["evidence_depth"] = "float"
    node_feats["evidence_contigs"] = "str"
    features["node"] = node_feats
    out.metadata["features"] = features
    return out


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
    evidence_graph_id: str = "evidence_assembly",
) -> CfaGraph:
    """Contract 3a (#302): build a new CFA keeping all ``base`` elements intact plus evidence-only nodes and bridges."""
    ev_seqs = _load_evidence_sequences(evidence)
    if alignment is None:
        alignment = align_evidence(base, ev_seqs, backend=backend, params=params, work_dir=work_dir)

    coloured_base = colour_by_evidence_assembly(base, ev_seqs, alignment=alignment)
    out = copy.deepcopy(coloured_base)

    # Ensure origin columns exist on nodes and edges
    if "origin" not in out.node_header:
        out.node_header.append("origin")
    if "origin" not in out.edge_header:
        out.edge_header.append("origin")
    if "evidence_span_count" not in out.edge_header:
        out.edge_header.append("evidence_span_count")
    aug_features = dict(out.metadata.get("features") or {})
    aug_node_feats = dict(aug_features.get("node") or {})
    aug_node_feats["origin"] = "str"
    aug_edge_feats = dict(aug_features.get("edge") or {})
    aug_edge_feats["origin"] = "str"
    aug_edge_feats["evidence_span_count"] = "int"
    aug_features["node"] = aug_node_feats
    aug_features["edge"] = aug_edge_feats
    out.metadata["features"] = aug_features

    for row in out.nodes:
        cfrac = float(row.get("evidence_cov_frac", 0.0) or 0.0)
        row["origin"] = "both" if cfrac > 0.0 else "base"

    existing_edges: set[tuple[str, str, str]] = set()
    for erow in out.edges:
        src = str(erow["source"])
        dst = str(erow["target"])
        orient = str(erow.get("orientation") or "++")
        existing_edges.add((src, dst, orient))
        erow["origin"] = "base"
        erow["evidence_span_count"] = "0"

    # Add evidence-only nodes from uncovered evidence segments
    unaligned = unaligned_evidence_segments(alignment, ev_seqs, min_unaligned=min_unaligned)
    existing_node_ids = {str(r["node_id"]) for r in out.nodes}
    added_nodes = 0
    for seg in unaligned:
        new_id = f"ev_{seg.evidence_id}_{seg.start}_{seg.end}"
        if new_id in existing_node_ids:
            continue
        existing_node_ids.add(new_id)
        out.sequences[new_id] = seg.sequence
        new_row = {col: "" for col in out.node_header}
        new_row["node_id"] = new_id
        if "length" in new_row:
            new_row["length"] = str(len(seg.sequence))
        new_row["evidence_cov_frac"] = "1.000000"
        new_row["evidence_identity"] = "1.000000"
        new_row["evidence_depth"] = "1.000"
        new_row["evidence_contigs"] = seg.evidence_id
        new_row["origin"] = "evidence"
        out.nodes.append(new_row)
        added_nodes += 1

    # Count bridging transitions across evidence chains
    chains = evidence_chains(alignment)
    bridge_counts: dict[tuple[str, str, str], int] = {}
    for _ev_id, chain in chains.items():
        for idx in range(len(chain) - 1):
            a = chain[idx]
            b = chain[idx + 1]
            if a.node_id == b.node_id or a.transition_orientation is None:
                continue
            key = (a.node_id, b.node_id, a.transition_orientation)
            if key not in existing_edges:
                bridge_counts[key] = bridge_counts.get(key, 0) + 1

    existing_edge_ids = {str(r["edge_id"]) for r in out.edges}
    bridged_edge_labels: dict[str, list[str]] = {}
    added_edges = 0
    for idx, (src, dst, orient) in enumerate(sorted(bridge_counts), start=1):
        span = bridge_counts[(src, dst, orient)]
        if span < min_span_count:
            continue
        eid = f"ev_bridge_{idx}"
        while eid in existing_edge_ids:
            idx += 1
            eid = f"ev_bridge_{idx}"
        existing_edge_ids.add(eid)
        erow = {col: "" for col in out.edge_header}
        erow["edge_id"] = eid
        erow["source"] = src
        erow["target"] = dst
        if "orientation" in erow:
            erow["orientation"] = orient
        if "overlap" in erow:
            erow["overlap"] = "0"
        erow["origin"] = "bridged"
        erow["evidence_span_count"] = str(span)
        out.edges.append(erow)
        bridged_edge_labels[eid] = ["bridged"]
        added_edges += 1

    if bridged_edge_labels:
        out = paint_namespace(out, namespace="evidence_edge", node_values={}, edge_values=bridged_edge_labels)

    base_graph_id = str(base.metadata.get("graph_id", "base"))
    out.metadata["graph_id"] = f"{base_graph_id}__augmented__{evidence_graph_id}"
    out.metadata["source"] = {
        "parent_graph_id": [base_graph_id, evidence_graph_id],
        "base_graph_id": base_graph_id,
        "evidence_graph_id": evidence_graph_id,
        "method": alignment.metadata.get("method", backend),
        "tool_versions": alignment.metadata.get("tool_versions", {}),
        "parameters": {
            **(alignment.metadata.get("parameters") or {}),
            "min_unaligned": min_unaligned,
            "min_span_count": min_span_count,
        },
        "added_nodes": added_nodes,
        "added_edges": added_edges,
    }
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

    confirmed_eids = {
        str(erow["edge_id"])
        for erow in graph.edges
        if any(
            int(c["color_id"]) in [int(x) for x in str(erow.get("color_ids", "")).split(",") if x.strip()]
            and c["namespace"] == "evidence_edge"
            and c["value"] == "confirmed"
            for c in (graph.colors or [])
        )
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
    """Render an augmented/coloured CFA as Graphviz DOT showing origin and ``evidence_cov_frac`` gradient (#204)."""
    palette = {"ont": "#4C78A8", "base": "#4C78A8", "illumina": "#F58518", "evidence": "#F58518", "both": "#54A24B"}
    cid_to_src = {
        int(c["color_id"]): str(c["value"])
        for c in (graph.colors or [])
        if c["namespace"] == "assembly_source"
    }
    lines = ["digraph cross_assembly {", '  node [shape=box, style=filled, fontname="Helvetica"];']
    for row in graph.nodes:
        nid = str(row["node_id"])
        cids = [int(x) for x in str(row.get("color_ids", "")).split(",") if x.strip()]
        src = next((cid_to_src[c] for c in cids if c in cid_to_src), str(row.get("origin") or "base"))
        cfrac = float(row.get("evidence_cov_frac", 0.0) or 0.0)
        color = palette.get(src, "#999999")
        lines.append(
            f'  "{nid}" [label="{nid}\n{src} ({cfrac:.2f})", fillcolor="{color}"];'
        )
    for erow in graph.edges:
        src = str(erow["source"])
        dst = str(erow["target"])
        origin = str(erow.get("origin") or "base")
        style = "dashed" if origin == "bridged" else "solid"
        lines.append(f'  "{src}" -> "{dst}" [label="{origin}", style={style}];')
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
    base_label: str = "ont",
    evidence_label: str = "illumina",
    evidence_graph_id: str = "evidence_assembly",
) -> CfaGraph:
    """End-to-end orchestration (#333): align -> gradient colour -> augment -> paint ``assembly_source``."""
    augmented = augment_cfa(
        base,
        evidence,
        backend=backend,
        params=params,
        work_dir=work_dir,
        min_unaligned=min_unaligned,
        min_span_count=min_span_count,
        evidence_graph_id=evidence_graph_id,
    )
    return paint_assembly_source(augmented, base_label=base_label, evidence_label=evidence_label)
