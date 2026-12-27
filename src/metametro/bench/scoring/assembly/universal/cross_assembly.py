"""Cross-assembly validation scorer (#205).

Evaluates assembly-on-assembly gradient colouring and ``augment_cfa`` output
against ground-truth genome sequences without leaking truth into the graph.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Mapping

from metametro.bench.leakage import assert_no_target_leak
from metametro.bench.scoring.assembly.universal.lengths import n50
from metametro.converters.cfa_to_cdbg import cfa_to_cdbg
from metametro.errors import ContractError
from metametro.formats.cfa.model import CfaGraph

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


def _locate_node_in_genomes(
    node_seq: str,
    truth_genomes: Mapping[str, str],
) -> tuple[str, int, int, str] | None:
    """Return ``(genome_id, start, end, strand)`` for an exact node match in truth genomes."""
    seq = node_seq.upper()
    rc_seq = _rc(seq)
    for gid in sorted(truth_genomes):
        gseq = truth_genomes[gid].upper()
        pos = gseq.find(seq)
        if pos != -1:
            return (gid, pos, pos + len(seq), "+")
        pos_rc = gseq.find(rc_seq)
        if pos_rc != -1:
            return (gid, pos_rc, pos_rc + len(seq), "-")
    return None


def _genome_coverage_fraction(cfa: CfaGraph, truth_genomes: Mapping[str, str]) -> float:
    total_bp = sum(len(s) for s in truth_genomes.values())
    if total_bp == 0:
        return 0.0
    covered: dict[str, set[int]] = {gid: set() for gid in truth_genomes}
    for nid, seq in cfa.sequences.items():
        loc = _locate_node_in_genomes(seq, truth_genomes)
        if loc is None:
            continue
        gid, start, end, _strand = loc
        covered[gid].update(range(start, end))
    return sum(len(pos) for pos in covered.values()) / total_bp


def score_cross_assembly(
    base: CfaGraph,
    augmented: CfaGraph,
    *,
    truth_genomes: Mapping[str, str],
) -> CrossAssemblyMetrics:
    """Score gradient colouring and augmentation against ``truth_genomes``."""
    if not truth_genomes:
        raise ContractError(["score_cross_assembly requires non-empty truth_genomes"])
    assert_no_target_leak(base)
    assert_no_target_leak(augmented)

    node_locs = {
        nid: _locate_node_in_genomes(seq, truth_genomes)
        for nid, seq in augmented.sequences.items()
    }

    total_bridges = 0
    correct_bridges = 0
    chimeric_bridges = 0
    for erow in augmented.edges:
        if str(erow.get("origin") or "") != "bridged":
            continue
        total_bridges += 1
        src_loc = node_locs.get(str(erow["source"]))
        dst_loc = node_locs.get(str(erow["target"]))
        if src_loc is None or dst_loc is None:
            chimeric_bridges += 1
            continue
        sg, ss, se, sstrand = src_loc
        dg, ds, de, dstrand = dst_loc
        orient = str(erow.get("orientation") or "++")
        same_genome = sg == dg
        consistent_orient = orient == f"{sstrand}{dstrand}"
        consistent_order = (ss <= ds) if sstrand == "+" else (ss >= ds)
        if same_genome and consistent_orient and consistent_order:
            correct_bridges += 1
        else:
            chimeric_bridges += 1

    bridge_precision = (correct_bridges / total_bridges) if total_bridges > 0 else 1.0
    chimeric_rate = (chimeric_bridges / total_bridges) if total_bridges > 0 else 0.0

    base_cov = _genome_coverage_fraction(base, truth_genomes)
    aug_cov = _genome_coverage_fraction(augmented, truth_genomes)

    base_cdbg = cfa_to_cdbg(base)
    aug_cdbg = cfa_to_cdbg(augmented)
    base_n50 = n50([len(u.sequence) for u in base_cdbg.unitigs])
    aug_n50 = n50([len(u.sequence) for u in aug_cdbg.unitigs])

    # Mean absolute error between evidence_cov_frac and binary truth presence on base nodes
    errs: list[float] = []
    for row in augmented.nodes:
        if str(row.get("origin") or "") == "evidence":
            continue
        nid = str(row["node_id"])
        pred = float(row.get("evidence_cov_frac", 0.0) or 0.0)
        truth_present = 1.0 if node_locs.get(nid) is not None else 0.0
        errs.append(abs(pred - truth_present))
    mae = (sum(errs) / len(errs)) if errs else 0.0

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
        gradient_truth_mae=mae,
    )
