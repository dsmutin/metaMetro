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
    # Empty or all-zero / only taxon 0 -> None (S5.8: missing data is not zero)
    assert jaccard({}, {}) is None
    assert jaccard({0: 1.0}, {0: 1.0}) is None
    assert jaccard({1: 0.0}, {2: 0.0}) is None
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
    assert bray_curtis({}, {}) is None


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
        "unavailable_reasons",
    }
    assert scores["unavailable_reasons"] == {}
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


def test_degenerate_metrics_return_none_with_reasons_and_distinguish_real_zero() -> None:
    from metametro.bench.scoring import ProfilingTruth, score_profiling

    # 1) Both sides empty -> None with explicit reasons (S5.8)
    empty = abundance_scores({}, {})
    assert empty["bray_curtis"] is None
    assert empty["presence_f1"] is None
    assert empty["presence_precision"] is None
    assert empty["presence_recall"] is None
    assert empty["jaccard"] is None
    assert empty["pearson"] is None
    assert empty["spearman"] is None
    assert empty["r2"] is None
    assert empty["unavailable_reasons"] == {
        "bray_curtis": "empty_union",
        "pearson": "fewer_than_two_taxa",
        "spearman": "fewer_than_two_taxa",
        "r2": "fewer_than_two_taxa",
        "presence_f1": "empty_truth_and_predicted",
        "presence_precision": "no_predicted_taxa",
        "presence_recall": "no_truth_taxa",
        "jaccard": "empty_union",
    }

    # 2) Non-empty truth, empty prediction -> precision & F1 are None; recall & jaccard are real 0.0
    no_pred = abundance_scores({}, {1: 0.5, 2: 0.5})
    assert no_pred["bray_curtis"] == pytest.approx(1.0)
    assert no_pred["presence_precision"] is None
    assert no_pred["presence_f1"] is None
    assert no_pred["presence_recall"] == 0.0
    assert no_pred["jaccard"] == 0.0
    assert no_pred["unavailable_reasons"]["presence_precision"] == "no_predicted_taxa"
    assert no_pred["unavailable_reasons"]["presence_f1"] == "no_predicted_taxa"
    assert "presence_recall" not in no_pred["unavailable_reasons"]
    assert "jaccard" not in no_pred["unavailable_reasons"]

    # 3) Empty truth, non-empty prediction -> recall & F1 are None; precision & jaccard are real 0.0
    no_truth = abundance_scores({1: 1.0}, {})
    assert no_truth["presence_recall"] is None
    assert no_truth["presence_f1"] is None
    assert no_truth["presence_precision"] == 0.0
    assert no_truth["jaccard"] == 0.0
    assert no_truth["unavailable_reasons"]["presence_recall"] == "no_truth_taxa"
    assert no_truth["unavailable_reasons"]["presence_f1"] == "no_truth_taxa"

    # 4) Both non-empty and completely disjoint -> real 0.0 for presence metrics, BC=1.0
    disjoint = abundance_scores({1: 1.0}, {2: 1.0})
    assert disjoint["bray_curtis"] == pytest.approx(1.0)
    assert disjoint["presence_f1"] == 0.0
    assert disjoint["presence_precision"] == 0.0
    assert disjoint["presence_recall"] == 0.0
    assert disjoint["jaccard"] == 0.0
    assert "presence_f1" not in disjoint["unavailable_reasons"]
    assert "bray_curtis" not in disjoint["unavailable_reasons"]

    # 5) score_profiling propagates unavailable_reasons
    realized_empty = ProfilingTruth(abundances={}, source="realized", rank="species", origin="metadata.tsv")
    scored = score_profiling({}, realized_empty)
    assert scored["truth_source"] == "realized"
    assert scored["presence_f1"] is None
    assert scored["bray_curtis"] is None
    assert scored["unavailable_reasons"]["bray_curtis"] == "empty_union"


def test_pearson_spearman_unavailable_reasons() -> None:
    single = abundance_scores({1: 1.0}, {1: 1.0})
    assert single["pearson"] is None
    assert single["spearman"] is None
    assert single["r2"] is None
    assert single["unavailable_reasons"]["pearson"] == "fewer_than_two_taxa"
    assert single["unavailable_reasons"]["spearman"] == "fewer_than_two_taxa"
    assert single["unavailable_reasons"]["r2"] == "fewer_than_two_taxa"

    constant = abundance_scores({1: 0.5, 2: 0.5}, {1: 0.7, 2: 0.3})
    assert constant["pearson"] is None
    assert constant["spearman"] is None
    assert constant["unavailable_reasons"]["pearson"] == "zero_variance"
    assert constant["unavailable_reasons"]["spearman"] == "zero_variance"


def test_ncbi_pipeline_metric_row_handles_degenerate_none_metrics() -> None:
    row = ncbi_pipeline._metric_row("kraken2", "reads", "read_count", {}, {}, None, truth_source="realized")
    fields = row.split("\t")
    assert len(fields) == 15
    assert fields[0:4] == ["kraken2", "reads", "read_count", "realized"]
    # bray_curtis(5), pearson(6), spearman(7), r2(8), presence_f1(9), precision(10), recall(11), jaccard(12) -> ""
    assert fields[5:13] == ["", "", "", "", "", "", "", ""]
