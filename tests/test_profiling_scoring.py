"""Mandatory tests for unified profiling metrics and Jaccard (#1363, S5.5)."""

from __future__ import annotations

import sys

import pytest

from metametro.bench.data.universal import community, ncbi_pipeline
from metametro.bench.scoring import (
    abundance_scores,
    bray_curtis,
    jaccard,
    l1,
    pearson,
    presence_f1,
    presence_scores,
    r_squared,
    spearman,
)

pytestmark = pytest.mark.mandatory


def test_jaccard_and_presence_scores_exact_values() -> None:
    pred = {0: 0.2, 1: 0.5, 2: 0.3, 3: 0.0}
    truth = {0: 0.1, 1: 0.6, 4: 0.3}
    # Taxon 0 ignored; active sets: pred={1, 2}, truth={1, 4} -> tp=1, fp=1, fn=1, union=3
    assert jaccard(pred, truth) == pytest.approx(1 / 3)
    assert presence_f1(pred, truth) == pytest.approx(0.5)
    ps = presence_scores(pred, truth)
    assert ps["tp"] == 1.0 and ps["fp"] == 1.0 and ps["fn"] == 1.0
    assert ps["precision"] == pytest.approx(0.5)
    assert ps["recall"] == pytest.approx(0.5)
    assert ps["f1"] == pytest.approx(0.5)
    assert ps["jaccard"] == pytest.approx(1 / 3)


def test_jaccard_threshold_and_empty_edge_cases() -> None:
    # Empty or all-zero / only taxon 0 -> 0.0
    assert jaccard({}, {}) == 0.0
    assert jaccard({0: 1.0}, {0: 1.0}) == 0.0
    assert jaccard({1: 0.0}, {2: 0.0}) == 0.0
    # Identical sets -> 1.0
    assert jaccard({1: 0.4, 2: 0.6}, {1: 10.0, 2: 20.0}) == pytest.approx(1.0)
    # Disjoint sets -> 0.0
    assert jaccard({1: 1.0}, {2: 1.0}) == 0.0
    # minimum threshold filters low-abundance taxa
    assert jaccard({1: 0.9, 2: 0.01}, {1: 0.9, 2: 0.5}, minimum=0.05) == pytest.approx(0.5)


def test_l1_and_bray_curtis_truth_rescaling() -> None:
    # truth {1: 30, 2: 70} rescales to {1: 0.3, 2: 0.7}
    pred = {1: 0.5, 2: 0.5}
    truth = {1: 30.0, 2: 70.0}
    assert l1(pred, truth) == pytest.approx(0.4)
    # shared = min(0.5, 0.3) + min(0.5, 0.7) = 0.8, union = 2.0 -> BC = 1 - 1.6/2 = 0.2
    assert bray_curtis(pred, truth) == pytest.approx(0.2)
    assert bray_curtis({}, {}) == 0.0


def test_pearson_spearman_and_r_squared() -> None:
    # Perfect monotone non-linear -> Spearman = 1.0, Pearson < 1.0
    xs = [1.0, 2.0, 3.0, 4.0]
    ys = [1.0, 4.0, 9.0, 16.0]
    p = pearson(xs, ys)
    s = spearman(xs, ys)
    assert p is not None and 0.95 < p < 1.0
    assert s == pytest.approx(1.0)
    assert r_squared(p) == pytest.approx(p * p)
    # Negative correlation -> r_squared discards sign
    assert r_squared(-0.8) == pytest.approx(0.64)
    assert r_squared(None) is None
    # Ties in Spearman use average ranks
    assert spearman([1.0, 1.0, 3.0], [2.0, 2.0, 5.0]) == pytest.approx(1.0)
    # Undefined cases
    assert pearson([1.0], [1.0]) is None
    assert spearman([1.0], [1.0]) is None
    assert pearson([1.0, 1.0], [1.0, 2.0]) is None
    assert spearman([1.0, 1.0], [1.0, 2.0]) is None


def test_abundance_scores_unified_keys_and_zero_filtering() -> None:
    # Zero entry in predicted (taxon 99) must not enter correlation vectors
    pred = {1: 0.7, 2: 0.3, 99: 0.0}
    truth = {1: 70.0, 2: 30.0}
    scores = abundance_scores(pred, truth)
    assert set(scores) == {
        "l1",
        "bray_curtis",
        "pearson",
        "spearman",
        "r2",
        "presence_f1",
        "presence_precision",
        "presence_recall",
        "jaccard",
    }
    assert scores["l1"] == pytest.approx(0.0)
    assert scores["bray_curtis"] == pytest.approx(0.0)
    assert scores["pearson"] == pytest.approx(1.0)
    assert scores["spearman"] == pytest.approx(1.0)
    assert scores["r2"] == pytest.approx(1.0)
    assert scores["presence_f1"] == pytest.approx(1.0)
    assert scores["jaccard"] == pytest.approx(1.0)


def test_abundance_scores_imperfect_profile_matches_individual_metrics() -> None:
    pred = {1: 0.6, 2: 0.2, 3: 0.2}
    truth = {1: 50.0, 2: 30.0, 4: 20.0}
    scores = abundance_scores(pred, truth)
    # truth_rel = {1: 0.5, 2: 0.3, 4: 0.2}; |0.6-0.5| + |0.2-0.3| + |0.2-0| + |0-0.2| = 0.6
    assert scores["l1"] == pytest.approx(0.6)
    assert scores["bray_curtis"] == pytest.approx(0.3)
    # active sets {1, 2, 3} vs {1, 2, 4} -> tp=2, fp=1, fn=1, union=4 -> jaccard=0.5, f1=2/3
    assert scores["jaccard"] == pytest.approx(0.5)
    assert scores["presence_f1"] == pytest.approx(2 / 3)
    assert scores["r2"] == pytest.approx(scores["pearson"] ** 2)


def test_community_delegates_to_canonical_profiling_metrics() -> None:
    pred = {1: 0.6, 2: 0.4}
    truth = {1: 0.5, 3: 0.5}
    assert community.r_squared(-0.5) == pytest.approx(0.25)
    assert community.r_squared(None) is None
    res = community.presence_f1(pred, truth)
    assert res == presence_scores(pred, truth)
    assert res["jaccard"] == pytest.approx(1 / 3)


def test_ncbi_pipeline_metric_row_uses_canonical_scores_without_metamalevich(monkeypatch: pytest.MonkeyPatch) -> None:
    # Block metamalevich import to verify ncbi_pipeline._metric_row no longer depends on it
    monkeypatch.setitem(sys.modules, "metamalevich", None)
    monkeypatch.setitem(sys.modules, "metamalevich.evaluate", None)
    row = ncbi_pipeline._metric_row(
        "kraken2",
        "reads",
        "read_count",
        {1: 0.6, 2: 0.4},
        {1: 0.5, 3: 0.5},
        {"f1": 0.8, "accuracy": 0.9},
    )
    fields = row.split("\t")
    # 15 columns: method, graph, weight, truth_source, l1, bray_curtis, pearson, spearman, r2,
    # presence_f1, presence_precision, presence_recall, jaccard, node_f1, node_accuracy
    assert len(fields) == 15
    assert fields[0:4] == ["kraken2", "reads", "read_count", "requested"]
    assert float(fields[12]) == pytest.approx(1 / 3, rel=1e-5)  # jaccard
    assert fields[13] == "0.8"
    assert fields[14] == "0.9"
