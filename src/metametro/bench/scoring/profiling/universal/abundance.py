"""Canonical profiling scores and truth-source helpers (#1363, #1364; S5.5, S5.6).

Truth is passed in by the caller and is not read from the graph.
"""

from __future__ import annotations

from dataclasses import dataclass
import math
from pathlib import Path
from typing import Any, Mapping

from metametro.contracts.assembly import load_read_metadata
from metametro.errors import ContractError

TRUTH_SOURCES: tuple[str, ...] = ("requested", "realized")


def _strip_mate_suffix(read_id: str) -> str:
    if read_id.endswith("/1") or read_id.endswith("/2"):
        return read_id[:-2]
    return read_id


def _roll_taxid_to_rank(
    taxid: int,
    parents: Mapping[int, int],
    ranks: Mapping[int, str],
    rank: str,
) -> int:
    current = taxid
    seen: set[int] = set()
    while current not in seen:
        seen.add(current)
        if ranks.get(current) == rank:
            return current
        parent = parents.get(current)
        if parent is None or parent == current:
            break
        current = parent
    raise ContractError([f"taxid {taxid} has no ancestor at rank {rank!r}"])


@dataclass(frozen=True)
class ProfilingTruth:
    """Relative-abundance ground truth tagged with its source (``requested`` vs ``realized``)."""

    abundances: dict[int, float]
    source: str
    rank: str = "species"
    origin: str = ""
    total_fragments: int = 0
    ambiguous_skipped: int = 0

    def __post_init__(self) -> None:
        if self.source not in TRUTH_SOURCES:
            raise ContractError(
                [f"truth source must be one of {TRUTH_SOURCES}, got {self.source!r}"]
            )


def requested_truth_from_counts(
    counts: Mapping[int, float],
    *,
    rank: str = "species",
    origin: str = "abundance.csv",
) -> ProfilingTruth:
    """Build a ``requested`` ``ProfilingTruth`` from requested taxon counts or weights."""
    cleaned: dict[int, float] = {}
    for taxon_id, value in counts.items():
        fval = float(value)
        if not math.isfinite(fval):
            raise ContractError([f"requested count for taxon {taxon_id} must be finite, got {value!r}"])
        if fval < 0:
            raise ContractError([f"requested count for taxon {taxon_id} must be non-negative"])
        if fval > 0:
            cleaned[int(taxon_id)] = cleaned.get(int(taxon_id), 0.0) + fval
    total = sum(cleaned.values())
    rel = {k: v / total for k, v in cleaned.items()} if total > 0 else {}
    return ProfilingTruth(
        abundances=rel,
        source="requested",
        rank=rank,
        origin=origin,
        total_fragments=int(round(total)) if total > 0 else 0,
    )


def realized_truth_from_read_metadata(
    truth_tsv: Path | str,
    genome_to_taxid: Mapping[str, int],
    parents: Mapping[int, int] | None = None,
    ranks: Mapping[int, str] | None = None,
    *,
    rank: str = "species",
    origin: str = "",
) -> ProfilingTruth:
    """Compute ``realized`` relative abundance from simulated read metadata (S5.6).

    Reads ``ground_truth/read_to_genome.tsv`` (4 columns) or ``reads/metadata.tsv``
    (6 columns), collapses ``/1`` and ``/2`` mates to one fragment (raising
    ``ContractError`` on conflicting mate genomes or mixed ambiguous flags), skips
    ``ambiguous=yes`` rows, optionally rolls taxids to ``rank`` when ``parents``
    and ``ranks`` are provided, and normalizes counts to sum to 1.
    """
    path = Path(truth_tsv)
    if not path.is_file():
        raise ContractError([f"read metadata file not found: {path}"])
    if (parents is None) != (ranks is None):
        raise ContractError(["parents and ranks must both be provided or both be None"])

    try:
        rows = load_read_metadata(path)
    except ValueError as exc:
        raise ContractError([f"invalid read metadata file {path}: {exc}"]) from exc
    fragments: dict[str, tuple[str, bool]] = {}
    for row in rows:
        frag_id = _strip_mate_suffix(row["read_id"])
        genome_id = row["genome_id"]
        is_ambig = row.get("ambiguous", "no").strip().lower() == "yes"
        prev = fragments.get(frag_id)
        if prev is not None and prev != (genome_id, is_ambig):
            raise ContractError(
                [f"conflicting mate metadata for fragment {frag_id!r}: {prev} vs {(genome_id, is_ambig)}"]
            )
        fragments[frag_id] = (genome_id, is_ambig)

    counts: dict[int, int] = {}
    ambiguous_skipped = 0
    for frag_id, (genome_id, is_ambig) in fragments.items():
        if is_ambig:
            ambiguous_skipped += 1
            continue
        if genome_id not in genome_to_taxid:
            raise ContractError([f"genome_id {genome_id!r} (fragment {frag_id!r}) missing from genome_to_taxid"])
        taxid = int(genome_to_taxid[genome_id])
        if parents is not None and ranks is not None:
            taxid = _roll_taxid_to_rank(taxid, parents, ranks, rank)
        counts[taxid] = counts.get(taxid, 0) + 1

    total = sum(counts.values())
    rel = {k: v / total for k, v in counts.items()} if total > 0 else {}
    return ProfilingTruth(
        abundances=rel,
        source="realized",
        rank=rank,
        origin=origin or path.name,
        total_fragments=total,
        ambiguous_skipped=ambiguous_skipped,
    )


def _rescale_truth(truth: dict[int, float]) -> dict[int, float]:
    truth_sum = sum(truth.values())
    return {key: value / truth_sum for key, value in truth.items()} if truth_sum else {}


def l1(predicted: dict[int, float], truth: dict[int, float]) -> float:
    """L1 distance after ``truth`` is rescaled to sum to 1. ``predicted`` is used as given."""
    truth_rel = _rescale_truth(truth)
    keys = set(truth_rel) | set(predicted)
    return sum(abs(predicted.get(key, 0.0) - truth_rel.get(key, 0.0)) for key in keys)


def bray_curtis(predicted: dict[int, float], truth: dict[int, float]) -> float | None:
    """Bray–Curtis distance on the same rescaling as ``l1``.

    Returns ``None`` when ``union <= 0`` (no positive mass on either side; S5.8).
    """
    truth_rel = _rescale_truth(truth)
    keys = set(truth_rel) | set(predicted)
    union = sum(predicted.get(key, 0.0) + truth_rel.get(key, 0.0) for key in keys)
    if union <= 0:
        return None
    shared = sum(min(predicted.get(key, 0.0), truth_rel.get(key, 0.0)) for key in keys)
    return 1.0 - (2.0 * shared / union)


def pearson(xs: list[float], ys: list[float]) -> float | None:
    """Pearson correlation. ``None`` when either side has no variance or fewer than two points."""
    n = len(xs)
    if n < 2 or n != len(ys):
        return None
    mean_x = sum(xs) / n
    mean_y = sum(ys) / n
    num = sum((x - mean_x) * (y - mean_y) for x, y in zip(xs, ys))
    den_x = math.sqrt(sum((x - mean_x) ** 2 for x in xs))
    den_y = math.sqrt(sum((y - mean_y) ** 2 for y in ys))
    if den_x == 0 or den_y == 0:
        return None
    return num / (den_x * den_y)


def _average_ranks(values: list[float]) -> list[float]:
    order = sorted(range(len(values)), key=values.__getitem__)
    ranks = [0.0] * len(values)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and values[order[j + 1]] == values[order[i]]:
            j += 1
        avg_rank = 0.5 * (i + j) + 1.0
        for k in range(i, j + 1):
            ranks[order[k]] = avg_rank
        i = j + 1
    return ranks


def spearman(xs: list[float], ys: list[float]) -> float | None:
    """Spearman rank correlation (average ranks for ties). ``None`` when undefined."""
    if len(xs) < 2 or len(xs) != len(ys):
        return None
    return pearson(_average_ranks(xs), _average_ranks(ys))


def r_squared(r: float | None) -> float | None:
    """Square of the Pearson correlation. The sign of the correlation is discarded."""
    if r is None:
        return None
    return r * r


def presence_scores(
    predicted: dict[int, float],
    truth: dict[int, float],
    *,
    minimum: float = 0.0,
) -> dict[str, Any]:
    """Set precision, recall, F1, Jaccard, TP/FP/FN, and ``unavailable_reasons`` for taxa > ``minimum``.

    Taxon 0 (unclassified) is ignored. Under S5.8, empty-denominator cases return ``None``
    with a machine-readable reason in ``unavailable_reasons`` rather than ``0.0``, while
    non-empty disjoint sets return real ``0.0``.
    """
    truth_ids = {taxon_id for taxon_id, value in truth.items() if taxon_id != 0 and value > minimum}
    pred_ids = {taxon_id for taxon_id, value in predicted.items() if taxon_id != 0 and value > minimum}
    tp = len(truth_ids & pred_ids)
    fp = len(pred_ids - truth_ids)
    fn = len(truth_ids - pred_ids)
    union = len(truth_ids | pred_ids)
    reasons: dict[str, str] = {}

    if tp + fp > 0:
        precision: float | None = tp / (tp + fp)
    else:
        precision = None
        reasons["precision"] = "no_predicted_taxa"

    if tp + fn > 0:
        recall: float | None = tp / (tp + fn)
    else:
        recall = None
        reasons["recall"] = "no_truth_taxa"

    if union == 0:
        f1: float | None = None
        reasons["f1"] = "empty_truth_and_predicted"
    elif tp + fn == 0:
        f1 = None
        reasons["f1"] = "no_truth_taxa"
    elif tp + fp == 0:
        f1 = None
        reasons["f1"] = "no_predicted_taxa"
    elif tp == 0:
        f1 = 0.0
    else:
        assert precision is not None and recall is not None
        f1 = 2.0 * precision * recall / (precision + recall)

    if union == 0:
        jacc: float | None = None
        reasons["jaccard"] = "empty_union"
    else:
        jacc = tp / union

    return {
        "precision": precision,
        "recall": recall,
        "f1": f1,
        "jaccard": jacc,
        "tp": float(tp),
        "fp": float(fp),
        "fn": float(fn),
        "unavailable_reasons": reasons,
    }


def presence_f1(predicted: dict[int, float], truth: dict[int, float], *, minimum: float = 0.0) -> float | None:
    """Set F1 of taxa whose abundance is above ``minimum`` (``None`` when either set is empty; S5.8)."""
    return presence_scores(predicted, truth, minimum=minimum)["f1"]


def jaccard(predicted: dict[int, float], truth: dict[int, float], *, minimum: float = 0.0) -> float | None:
    """Set Jaccard index ``|P ∩ T| / |P ∪ T|`` for taxa > ``minimum`` (``None`` when both sets are empty; S5.8)."""
    return presence_scores(predicted, truth, minimum=minimum)["jaccard"]


def abundance_scores(
    predicted: dict[int, float],
    truth: dict[int, float],
    *,
    minimum: float = 0.0,
) -> dict[str, Any]:
    """Unified profiling metrics on relative abundances with ``unavailable_reasons`` (S5.5, S5.8).

    ``truth`` is rescaled to sum to 1. ``predicted`` is used as given (non-positive
    entries are filtered out before computing correlation vectors and distances so
    absent taxa do not distort Pearson/Spearman).
    """
    truth_rel = _rescale_truth(truth)
    pred_rel = {key: float(value) for key, value in predicted.items() if value > 0}
    keys = sorted(set(truth_rel) | set(pred_rel))
    xs = [truth_rel.get(key, 0.0) for key in keys]
    ys = [pred_rel.get(key, 0.0) for key in keys]
    bc = bray_curtis(pred_rel, truth_rel)
    p = pearson(xs, ys)
    s = spearman(xs, ys)
    r2_val = r_squared(p)
    presence = presence_scores(predicted, truth, minimum=minimum)

    reasons: dict[str, str] = {}
    if bc is None:
        reasons["bray_curtis"] = "empty_union"
    if p is None:
        reasons["pearson"] = "fewer_than_two_taxa" if len(xs) < 2 else "zero_variance"
    if s is None:
        reasons["spearman"] = "fewer_than_two_taxa" if len(xs) < 2 else "zero_variance"
    if r2_val is None:
        reasons["r2"] = reasons["pearson"]
    pres_reasons = presence["unavailable_reasons"]
    for src_key, dst_key in (
        ("f1", "presence_f1"),
        ("precision", "presence_precision"),
        ("recall", "presence_recall"),
        ("jaccard", "jaccard"),
    ):
        if src_key in pres_reasons:
            reasons[dst_key] = pres_reasons[src_key]

    return {
        "l1": l1(pred_rel, truth_rel),
        "bray_curtis": bc,
        "pearson": p,
        "spearman": s,
        "r2": r2_val,
        "presence_f1": presence["f1"],
        "presence_precision": presence["precision"],
        "presence_recall": presence["recall"],
        "jaccard": presence["jaccard"],
        "unavailable_reasons": reasons,
    }


def score_profiling(
    predicted: dict[int, float],
    truth: ProfilingTruth | dict[int, float],
    *,
    minimum: float = 0.0,
    truth_source: str | None = None,
) -> dict[str, Any]:
    """Score ``predicted`` against ``truth`` and attach explicit truth provenance (S5.6)."""
    if isinstance(truth, ProfilingTruth):
        if truth_source is not None and truth_source != truth.source:
            raise ContractError(
                [f"truth_source {truth_source!r} conflicts with ProfilingTruth.source {truth.source!r}"]
            )
        truth_abund = truth.abundances
        src = truth.source
        rank = truth.rank
        origin = truth.origin
    else:
        if truth_source is None or truth_source not in TRUTH_SOURCES:
            raise ContractError(
                [f"truth_source must be one of {TRUTH_SOURCES} when passing a raw truth dict, got {truth_source!r}"]
            )
        truth_abund = truth
        src = truth_source
        rank = ""
        origin = ""
    scores: dict[str, Any] = dict(abundance_scores(predicted, truth_abund, minimum=minimum))
    scores["truth_source"] = src
    scores["truth_rank"] = rank
    scores["truth_origin"] = origin
    return scores


def compare_requested_vs_realized(
    requested: ProfilingTruth | dict[int, float],
    realized: ProfilingTruth | dict[int, float],
    *,
    minimum: float = 0.0,
) -> dict[str, float | None]:
    """Quantify drift between requested community abundance and realized read composition."""
    if isinstance(requested, ProfilingTruth):
        if requested.source != "requested":
            raise ContractError([f"expected source='requested', got {requested.source!r}"])
        req_abund = requested.abundances
    else:
        req_abund = requested
    if isinstance(realized, ProfilingTruth):
        if realized.source != "realized":
            raise ContractError([f"expected source='realized', got {realized.source!r}"])
        real_abund = realized.abundances
    else:
        real_abund = realized
    if (
        isinstance(requested, ProfilingTruth)
        and isinstance(realized, ProfilingTruth)
        and requested.rank
        and realized.rank
        and requested.rank != realized.rank
    ):
        raise ContractError(
            [f"cannot compare requested rank {requested.rank!r} against realized rank {realized.rank!r}"]
        )
    return abundance_scores(real_abund, req_abund, minimum=minimum)


__all__ = [
    "ProfilingTruth",
    "TRUTH_SOURCES",
    "abundance_scores",
    "bray_curtis",
    "compare_requested_vs_realized",
    "jaccard",
    "l1",
    "pearson",
    "presence_f1",
    "presence_scores",
    "r_squared",
    "realized_truth_from_read_metadata",
    "requested_truth_from_counts",
    "score_profiling",
    "spearman",
]
