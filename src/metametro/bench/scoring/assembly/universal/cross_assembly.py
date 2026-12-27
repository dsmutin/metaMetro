"""Cross-assembly validation scorer (#205).

Evaluates assembly-on-assembly gradient colouring and ``augment_cfa`` output
against ground-truth genome sequences (supporting noisy ONT sequences via
approximate k-mer seed alignment or explicit ``ground_truth/`` mappings)
without leaking truth into the graph.
"""

from __future__ import annotations

import statistics
from dataclasses import dataclass, field
from typing import Mapping

from metametro.bench.leakage import assert_no_target_leak
from metametro.bench.scoring.assembly.universal.lengths import n50
from metametro.converters.cfa_to_cdbg import cfa_to_cdbg
from metametro.errors import ContractError
from metametro.formats.cfa.model import CfaGraph
from metametro.formats.cfa.validator import parse_color_set

_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def _rc(seq: str) -> str:
    return seq.translate(_COMP)[::-1]


@dataclass(frozen=True)
class CrossAssemblyMetrics:
    """Quantitative metrics comparing a base CFA against an augmented CFA."""

    base_nodes: int
    augmented_nodes: int
    added_nodes: int
    base_edges: int
    augmented_edges: int
    added_edges: int
    total_bridges: int
    correct_bridges: int
    chimeric_bridges: int
    bridge_precision: float
    chimeric_rate: float
    base_genome_cov_frac: float
    augmented_genome_cov_frac: float
    coverage_gain: float
    base_unitig_n50: int
    augmented_unitig_n50: int
    gradient_truth_mae: float
    support_bin_accuracy: dict[str, float] = field(default_factory=dict)
    support_bin_counts: dict[str, int] = field(default_factory=dict)
    identity_error_mae: float = 0.0
    evidence_group_precision: float = 1.0
    evidence_group_recall: float = 1.0
    confirmed_edges_total: int = 0
    confirmed_edges_correct: int = 0
    confirmed_edge_precision: float = 1.0
    chimeric_rate_by_span_threshold: dict[int, float] = field(default_factory=dict)


def _build_genome_index(truth_genomes: Mapping[str, str], k: int) -> dict[str, dict[str, list[int]]]:
    idx: dict[str, dict[str, list[int]]] = {}
    for gid in sorted(truth_genomes):
        gseq = truth_genomes[gid].upper()
        gmap: dict[str, list[int]] = {}
        for pos in range(0, max(0, len(gseq) - k + 1)):
            gmap.setdefault(gseq[pos : pos + k], []).append(pos)
        idx[gid] = gmap
    return idx


def _window_identity(seq: str, ref_slice: str) -> float:
    if not seq or not ref_slice:
        return 0.0
    n = min(len(seq), len(ref_slice))
    if n == 0:
        return 0.0
    # Allow +-2 bp local shift for small ONT indels
    best = 0.0
    for shift in (0, -1, 1, -2, 2):
        if shift == 0:
            a, b = seq[:n], ref_slice[:n]
        elif shift > 0:
            a, b = seq[shift:], ref_slice[: max(0, len(seq) - shift)]
        else:
            s = -shift
            a, b = seq[: max(0, len(ref_slice) - s)], ref_slice[s:]
        m = min(len(a), len(b))
        if m == 0:
            continue
        matches = sum(1 for ca, cb in zip(a[:m], b[:m]) if ca == cb)
        score = matches / max(len(seq), len(ref_slice))
        if score > best:
            best = score
    return best


def locate_sequence_in_genomes(
    node_seq: str,
    truth_genomes: Mapping[str, str],
    *,
    k: int = 9,
    min_identity: float = 0.75,
    genome_index: Mapping[str, Mapping[str, list[int]]] | None = None,
) -> tuple[str, int, int, str, float] | None:
    """Locate ``node_seq`` in ``truth_genomes`` with exact match first, then k-mer seed fallback for noisy ONT (~5% error).

    Returns ``(genome_id, start, end, strand, estimated_identity)`` or ``None``.
    """
    seq = node_seq.upper()
    if not seq:
        return None
    rc_seq = _rc(seq)
    for gid in sorted(truth_genomes):
        gseq = truth_genomes[gid].upper()
        pos = gseq.find(seq)
        if pos != -1:
            return (gid, pos, pos + len(seq), "+", 1.0)
        pos_rc = gseq.find(rc_seq)
        if pos_rc != -1:
            return (gid, pos_rc, pos_rc + len(seq), "-", 1.0)

    eff_k = min(k, len(seq))
    if eff_k < 5:
        return None
    idx = genome_index if (genome_index is not None and eff_k == k) else _build_genome_index(truth_genomes, eff_k)
    bin_size = 8
    best_hit: tuple[float, int, str, int, int, str] | None = None
    for gid in sorted(truth_genomes):
        gseq = truth_genomes[gid].upper()
        gmap = idx.get(gid, {})
        if not gmap:
            continue
        for strand, oriented in (("+", seq), ("-", rc_seq)):
            diags: dict[int, list[int]] = {}
            for i in range(0, len(oriented) - eff_k + 1):
                kmer = oriented[i : i + eff_k]
                positions = gmap.get(kmer)
                if not positions:
                    continue
                for gpos in positions:
                    d = gpos - i
                    diags.setdefault(d // bin_size, []).append(d)
            if not diags:
                continue
            best_bin_vals = max(diags.values(), key=len)
            hit_count = len(best_bin_vals)
            min_hits = max(2, int((len(oriented) - eff_k + 1) * 0.10))
            if hit_count < min_hits:
                continue
            start = max(0, int(round(statistics.median(best_bin_vals))))
            end = min(len(gseq), start + len(oriented))
            if end <= start:
                continue
            ident = _window_identity(oriented, gseq[start:end])
            if ident < min_identity:
                continue
            cand = (ident, hit_count, gid, start, end, strand)
            if best_hit is None or cand[:2] > best_hit[:2]:
                best_hit = cand
    if best_hit is None:
        return None
    ident, _hits, gid, start, end, strand = best_hit
    return (gid, start, end, strand, ident)


def _locate_node_in_genomes(
    node_seq: str,
    truth_genomes: Mapping[str, str],
    *,
    genome_index: Mapping[str, Mapping[str, list[int]]] | None = None,
) -> tuple[str, int, int, str] | None:
    """Return ``(genome_id, start, end, strand)`` for exact or approximate ONT node match."""
    res = locate_sequence_in_genomes(node_seq, truth_genomes, genome_index=genome_index)
    if res is None:
        return None
    return res[:4]


def _genome_coverage_fraction(
    cfa: CfaGraph,
    truth_genomes: Mapping[str, str],
    *,
    node_locs: Mapping[str, tuple[str, int, int, str, float] | None],
) -> float:
    total_bp = sum(len(s) for s in truth_genomes.values())
    if total_bp == 0:
        return 0.0
    covered: dict[str, set[int]] = {gid: set() for gid in truth_genomes}
    for nid in cfa.sequences:
        loc = node_locs.get(nid)
        if loc is None:
            continue
        gid, start, end, _strand, _ident = loc
        if gid in covered:
            covered[gid].update(range(start, end))
    return sum(len(pos) for pos in covered.values()) / total_bp


def _namespace_values_by_id(graph: CfaGraph, namespace: str) -> dict[int, str]:
    return {
        int(c["color_id"]): str(c["value"])
        for c in (graph.colors or [])
        if c["namespace"] == namespace
    }


def _edge_is_consistent(
    src_loc: tuple[str, int, int, str, float] | None,
    dst_loc: tuple[str, int, int, str, float] | None,
    orient: str,
) -> bool:
    if src_loc is None or dst_loc is None:
        return False
    sg, ss, _se, sstrand, _si = src_loc
    dg, ds, _de, dstrand, _di = dst_loc
    if sg != dg:
        return False
    if orient == f"{sstrand}{dstrand}":
        return (ss <= ds) if sstrand == "+" else (ss >= ds)
    flip = {"+": "-", "-": "+"}
    rc_orient = f"{flip.get(dstrand, dstrand)}{flip.get(sstrand, sstrand)}"
    if orient == rc_orient:
        return (ds <= ss) if dstrand == "+" else (ds >= ss)
    return False


def score_cross_assembly(
    base: CfaGraph,
    augmented: CfaGraph,
    *,
    truth_genomes: Mapping[str, str],
    truth_node_map: Mapping[str, tuple[str, int, int, str]] | None = None,
    span_thresholds: tuple[int, ...] = (1, 2, 3),
    evidence_sequences: Mapping[str, str] | None = None,
) -> CrossAssemblyMetrics:
    """Score gradient colouring and augmentation against ``truth_genomes``."""
    if not truth_genomes:
        raise ContractError(["score_cross_assembly requires non-empty truth_genomes"])
    assert_no_target_leak(base)
    assert_no_target_leak(augmented)

    genome_index = _build_genome_index(truth_genomes, 9)
    all_seqs: dict[str, str] = {**base.sequences, **augmented.sequences}
    node_locs: dict[str, tuple[str, int, int, str, float] | None] = {}
    for nid, seq in all_seqs.items():
        if truth_node_map is not None and nid in truth_node_map:
            gid, s, e, st = truth_node_map[nid]
            gseq = truth_genomes.get(gid, "").upper()
            ident = _window_identity(seq.upper() if st == "+" else _rc(seq.upper()), gseq[s:e]) if gseq else 1.0
            node_locs[nid] = (gid, s, e, st, ident)
        else:
            node_locs[nid] = locate_sequence_in_genomes(seq, truth_genomes, genome_index=genome_index)

    total_bridges = 0
    correct_bridges = 0
    chimeric_bridges = 0
    bridge_records: list[tuple[int, bool]] = []
    for erow in augmented.edges:
        if str(erow.get("origin") or "") != "bridged":
            continue
        total_bridges += 1
        src_loc = node_locs.get(str(erow["source"]))
        dst_loc = node_locs.get(str(erow["target"]))
        orient = str(erow.get("orientation") or "++")
        is_ok = _edge_is_consistent(src_loc, dst_loc, orient)
        span_cnt = int(float(erow.get("evidence_span_count", 0) or 0))
        bridge_records.append((span_cnt, is_ok))
        if is_ok:
            correct_bridges += 1
        else:
            chimeric_bridges += 1

    bridge_precision = (correct_bridges / total_bridges) if total_bridges > 0 else 1.0
    chimeric_rate = (chimeric_bridges / total_bridges) if total_bridges > 0 else 0.0

    chimeric_rate_by_span_threshold: dict[int, float] = {}
    for thresh in span_thresholds:
        subset = [ok for span_cnt, ok in bridge_records if span_cnt >= thresh]
        if subset:
            chimeric_rate_by_span_threshold[thresh] = sum(1 for ok in subset if not ok) / len(subset)
        else:
            chimeric_rate_by_span_threshold[thresh] = 0.0

    base_cov = _genome_coverage_fraction(base, truth_genomes, node_locs=node_locs)
    aug_cov = _genome_coverage_fraction(augmented, truth_genomes, node_locs=node_locs)

    base_cdbg = cfa_to_cdbg(base)
    aug_cdbg = cfa_to_cdbg(augmented)
    base_n50 = int(n50([len(u.sequence) for u in base_cdbg.unitigs]))
    aug_n50 = int(n50([len(u.sequence) for u in aug_cdbg.unitigs]))

    # Support-bin accuracy and identity-vs-ONT-error MAE (#205 B4)
    support_cids = _namespace_values_by_id(augmented, "evidence_support")
    group_cids = _namespace_values_by_id(augmented, "evidence_group")
    edge_cids = _namespace_values_by_id(augmented, "evidence_edge")
    base_node_ids = {str(r["node_id"]) for r in base.nodes}

    # Genome of each supporting evidence contig (#205 R2 note): explicit sequences first, then
    # evidence-origin nodes of the augmented graph whose source_id names the contig.
    contig_seqs: dict[str, str] = dict(evidence_sequences or {})
    for row in augmented.nodes:
        if str(row.get("origin") or "") != "evidence":
            continue
        sid = str(row.get("source_id") or "").strip()
        if not sid:
            continue
        cid = sid.split(":", 1)[0]
        contig_seqs.setdefault(cid, augmented.sequences.get(str(row["node_id"]), ""))
    contig_genome: dict[str, str | None] = {}

    def _contig_genome(cid: str) -> str | None:
        if cid not in contig_genome:
            seq = contig_seqs.get(cid, "")
            loc_c = locate_sequence_in_genomes(seq, truth_genomes, genome_index=genome_index) if seq else None
            contig_genome[cid] = loc_c[0] if loc_c is not None else None
        return contig_genome[cid]

    bin_hits: dict[str, list[bool]] = {}
    id_errs: list[float] = []
    grad_errs: list[float] = []
    node_group: dict[str, str] = {}
    for row in augmented.nodes:
        nid = str(row["node_id"])
        if nid not in base_node_ids:
            continue
        loc = node_locs.get(nid)
        mapped = loc is not None
        cids = parse_color_set(str(row.get("color_set", "")))
        sbin = next((support_cids[c] for c in cids if c in support_cids), "none")
        supporting = [c for c in str(row.get("evidence_contigs") or "").split(",") if c.strip()]
        if supporting:
            # A supported node is correct only if its genome is the genome of a supporting contig.
            known = {g for g in (_contig_genome(c.strip()) for c in supporting) if g is not None}
            if known:
                ok = mapped and loc is not None and loc[0] in known
            else:
                ok = mapped
        else:
            ok = mapped
        bin_hits.setdefault(sbin, []).append(ok)
        grp = next((group_cids[c] for c in cids if c in group_cids), None)
        if grp is not None:
            node_group[nid] = grp
        cfrac = float(row.get("evidence_cov_frac", 0.0) or 0.0)
        grad_errs.append(abs(cfrac - (1.0 if mapped else 0.0)))
        if mapped and loc is not None and cfrac > 0.0:
            ev_ident = float(row.get("evidence_identity", 0.0) or 0.0)
            id_errs.append(abs(ev_ident - loc[4]))

    support_bin_accuracy = {
        b: (sum(1 for ok in vals if ok) / len(vals)) for b, vals in sorted(bin_hits.items()) if vals
    }
    support_bin_counts = {b: len(vals) for b, vals in sorted(bin_hits.items())}
    gradient_mae = (sum(grad_errs) / len(grad_errs)) if grad_errs else 0.0
    identity_error_mae = (sum(id_errs) / len(id_errs)) if id_errs else 0.0

    # Pairwise precision/recall of evidence_group against same-genome truth (#205 B4)
    mapped_base_nodes = sorted(nid for nid in base_node_ids if node_locs.get(nid) is not None)
    grp_tp = 0
    grp_fp = 0
    grp_fn = 0
    for i in range(len(mapped_base_nodes)):
        u = mapped_base_nodes[i]
        gu = node_locs[u][0]  # type: ignore[index]
        for j in range(i + 1, len(mapped_base_nodes)):
            v = mapped_base_nodes[j]
            gv = node_locs[v][0]  # type: ignore[index]
            same_truth = gu == gv
            same_group = (u in node_group) and (v in node_group) and (node_group[u] == node_group[v])
            if same_group and same_truth:
                grp_tp += 1
            elif same_group and not same_truth:
                grp_fp += 1
            elif not same_group and same_truth:
                grp_fn += 1
    ev_grp_prec = (grp_tp / (grp_tp + grp_fp)) if (grp_tp + grp_fp) > 0 else 1.0
    ev_grp_rec = (grp_tp / (grp_tp + grp_fn)) if (grp_tp + grp_fn) > 0 else 1.0

    # Confirmed base-edge precision (#205 B4)
    confirmed_total = 0
    confirmed_correct = 0
    for erow in augmented.edges:
        if str(erow.get("origin") or "base") != "base":
            continue
        cids = parse_color_set(str(erow.get("color_set", "")))
        is_confirmed = any(edge_cids.get(c) == "confirmed" for c in cids)
        if not is_confirmed:
            continue
        confirmed_total += 1
        src_loc = node_locs.get(str(erow["source"]))
        dst_loc = node_locs.get(str(erow["target"]))
        orient = str(erow.get("orientation") or "++")
        if _edge_is_consistent(src_loc, dst_loc, orient):
            confirmed_correct += 1
    confirmed_prec = (confirmed_correct / confirmed_total) if confirmed_total > 0 else 1.0

    return CrossAssemblyMetrics(
        base_nodes=len(base.nodes),
        augmented_nodes=len(augmented.nodes),
        added_nodes=len(augmented.nodes) - len(base.nodes),
        base_edges=len(base.edges),
        augmented_edges=len(augmented.edges),
        added_edges=len(augmented.edges) - len(base.edges),
        total_bridges=total_bridges,
        correct_bridges=correct_bridges,
        chimeric_bridges=chimeric_bridges,
        bridge_precision=bridge_precision,
        chimeric_rate=chimeric_rate,
        base_genome_cov_frac=base_cov,
        augmented_genome_cov_frac=aug_cov,
        coverage_gain=aug_cov - base_cov,
        base_unitig_n50=base_n50,
        augmented_unitig_n50=aug_n50,
        gradient_truth_mae=gradient_mae,
        support_bin_accuracy=support_bin_accuracy,
        support_bin_counts=support_bin_counts,
        identity_error_mae=identity_error_mae,
        evidence_group_precision=ev_grp_prec,
        evidence_group_recall=ev_grp_rec,
        confirmed_edges_total=confirmed_total,
        confirmed_edges_correct=confirmed_correct,
        confirmed_edge_precision=confirmed_prec,
        chimeric_rate_by_span_threshold=chimeric_rate_by_span_threshold,
    )
