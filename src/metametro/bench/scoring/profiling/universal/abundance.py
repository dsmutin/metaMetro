"""Canonical profiling scores (#1363, S5.5).

Truth is passed in by the caller and is not read from the graph.
"""

from __future__ import annotations

import math


def _rescale_truth(truth: dict[int, float]) -> dict[int, float]:
    truth_sum = sum(truth.values())
    return {key: value / truth_sum for key, value in truth.items()} if truth_sum else {}


def l1(predicted: dict[int, float], truth: dict[int, float]) -> float:
    """L1 distance after ``truth`` is rescaled to sum to 1. ``predicted`` is used as given."""
    truth_rel = _rescale_truth(truth)
    keys = set(truth_rel) | set(predicted)
    return sum(abs(predicted.get(key, 0.0) - truth_rel.get(key, 0.0)) for key in keys)


def bray_curtis(predicted: dict[int, float], truth: dict[int, float]) -> float:
    """Bray–Curtis distance on the same rescaling as ``l1``."""
    truth_rel = _rescale_truth(truth)
    keys = set(truth_rel) | set(predicted)
    union = sum(predicted.get(key, 0.0) + truth_rel.get(key, 0.0) for key in keys)
    if union <= 0:
        return 0.0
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
) -> dict[str, float]:
    """Set precision, recall, F1, Jaccard, and TP/FP/FN for taxa with abundance > ``minimum``.

    Taxon 0 (unclassified) is ignored.
    """
    truth_ids = {taxon_id for taxon_id, value in truth.items() if taxon_id != 0 and value > minimum}
    pred_ids = {taxon_id for taxon_id, value in predicted.items() if taxon_id != 0 and value > minimum}
    tp = len(truth_ids & pred_ids)
    fp = len(pred_ids - truth_ids)
    fn = len(truth_ids - pred_ids)
    union = len(truth_ids | pred_ids)
    precision = tp / (tp + fp) if tp + fp else 0.0
    recall = tp / (tp + fn) if tp + fn else 0.0
    f1 = 2.0 * precision * recall / (precision + recall) if precision + recall else 0.0
    jacc = tp / union if union else 0.0
    return {
        "precision": precision,
        "recall": recall,
        "f1": f1,
        "jaccard": jacc,
        "tp": float(tp),
        "fp": float(fp),
        "fn": float(fn),
    }


def presence_f1(predicted: dict[int, float], truth: dict[int, float], *, minimum: float = 0.0) -> float:
    """Set F1 of taxa whose abundance is above ``minimum``. Taxon 0 is ignored."""
    return presence_scores(predicted, truth, minimum=minimum)["f1"]


def jaccard(predicted: dict[int, float], truth: dict[int, float], *, minimum: float = 0.0) -> float:
    """Set Jaccard index ``|P ∩ T| / |P ∪ T|`` of taxa with abundance > ``minimum``. Taxon 0 is ignored."""
    return presence_scores(predicted, truth, minimum=minimum)["jaccard"]


def abundance_scores(
    predicted: dict[int, float],
    truth: dict[int, float],
    *,
    minimum: float = 0.0,
) -> dict[str, float | None]:
    """Unified profiling metrics on relative abundances.

    ``truth`` is rescaled to sum to 1. ``predicted`` is used as given (non-positive
    entries are filtered out before computing correlation vectors and distances so
    absent taxa do not distort Pearson/Spearman).
    """
    truth_rel = _rescale_truth(truth)
    pred_rel = {key: float(value) for key, value in predicted.items() if value > 0}
    keys = sorted(set(truth_rel) | set(pred_rel))
    xs = [truth_rel.get(key, 0.0) for key in keys]
    ys = [pred_rel.get(key, 0.0) for key in keys]
    p = pearson(xs, ys)
    s = spearman(xs, ys)
    presence = presence_scores(predicted, truth, minimum=minimum)
    return {
        "l1": l1(pred_rel, truth_rel),
        "bray_curtis": bray_curtis(pred_rel, truth_rel),
        "pearson": p,
        "spearman": s,
        "r2": r_squared(p),
        "presence_f1": presence["f1"],
        "presence_precision": presence["precision"],
        "presence_recall": presence["recall"],
        "jaccard": presence["jaccard"],
    }


__all__ = [
    "abundance_scores",
    "bray_curtis",
    "jaccard",
    "l1",
    "pearson",
    "presence_f1",
    "presence_scores",
    "r_squared",
    "spearman",
]
