"""Mandatory tests for universal colour feature importance (#198)."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from metametro.bench import build, load_bench_cdbg, load_bench_cfa, load_bench_cgt_with_labels
from metametro.bench.leakage import assert_no_target_leak
from metametro.bench.scoring.feature_importance.universal import (
    build_bench_truth_tables,
    compute_colour_feature_importance,
    load_node_truth,
    write_colour_importance,
    write_node_truth,
)
from metametro.bench.scoring.feature_importance.universal.colour_importance import (
    _ridge_permutation_importance,
)
from metametro.contracts.ds import run_ds
from metametro.errors import ContractError
from metametro.formats.cgt.predictions import predictions_from_ds

pytestmark = pytest.mark.mandatory


def test_colour_feature_importance_node_and_edge_on_bubble_bench(tmp_path: Path) -> None:
    """Compute node and edge colour feature importance on bubble_strain_2 without leakage (#198)."""
    outdir = tmp_path / "bubble_strain_2"
    build("bubble_strain_2", outdir=outdir)
    node_truth_path, edge_truth_path = build_bench_truth_tables(outdir)
    assert node_truth_path.is_file()
    assert edge_truth_path.is_file()
    assert_no_target_leak(load_bench_cfa(outdir))

    cdbg = load_bench_cdbg(outdir)
    cgt = load_bench_cgt_with_labels(outdir)
    result = run_ds(cgt, epochs=4, seed=0)
    node_preds = predictions_from_ds(result)
    edge_preds = {lk.link_id: 1 for lk in cdbg.links}

    # Explicit node_class_names and inferred (omitted) node_class_names must agree (#198 B4).
    report_explicit = compute_colour_feature_importance(
        outdir,
        node_predictions=node_preds,
        edge_predictions=edge_preds,
        node_class_names=cgt.metadata["node_class_names"],
        n_repeats=5,
        seed=0,
    )
    report_inferred = compute_colour_feature_importance(
        outdir,
        node_predictions=node_preds,
        edge_predictions=edge_preds,
        n_repeats=5,
        seed=0,
    )
    assert report_explicit.n_nodes == len(cdbg.unitigs)
    assert report_inferred.n_nodes == report_explicit.n_nodes
    assert report_inferred.node_by_namespace == pytest.approx(report_explicit.node_by_namespace, abs=1e-9)
    assert report_explicit.n_edges == len(cdbg.links)
    assert "read_accession" in report_explicit.excluded_namespaces
    assert "taxon" in report_explicit.excluded_namespaces
    assert set(report_explicit.node_by_namespace).isdisjoint({"taxon", "genome", "read_accession", "accession"})

    tsv = write_colour_importance(report_explicit, tmp_path / "importance.tsv")
    assert tsv.is_file()
    assert "level\tfeature\timportance" in tsv.read_text(encoding="utf-8")


def test_colour_feature_importance_excludes_bench_gold_namespace_on_mock_bubble(tmp_path: Path) -> None:
    """#198 B1: mock_bubble gold namespace ``genome`` is excluded from features."""
    outdir = tmp_path / "mock_bubble"
    build("mock_bubble", outdir=outdir)
    build_bench_truth_tables(outdir)
    cdbg = load_bench_cdbg(outdir)
    truth = load_node_truth(outdir)
    # Also test CFA member id alias resolution (#198 B2).
    cfa_keyed_preds = {u.members[0]: truth[u.unitig_id] for u in cdbg.unitigs if u.unitig_id in truth}
    report = compute_colour_feature_importance(
        outdir,
        node_predictions=cfa_keyed_preds,
        n_repeats=5,
        seed=0,
    )
    assert "genome" in report.excluded_namespaces
    assert "genome" not in report.node_by_namespace
    assert all(not k.startswith("genome:") for k in report.node_by_color)


def test_colour_feature_importance_read_bench_and_sentinel_filtering(tmp_path: Path) -> None:
    """#198 B2 & B3: read bench builds truth from genomes/ and sentinel labels are excluded."""
    outdir = tmp_path / "synthetic_reads_2"
    build("synthetic_reads_2", outdir=outdir)
    node_truth_path, _ = build_bench_truth_tables(outdir)
    assert node_truth_path.is_file()
    truth = load_node_truth(outdir)
    assert len(truth) >= 1
    assert all(v not in {"unclassified", "unlabelled"} for v in truth.values())

    # Sentinel labels written manually must never be scored as errors (#198 B3).
    cdbg = load_bench_cdbg(outdir)
    if len(cdbg.unitigs) >= 2:
        first_uid = cdbg.unitigs[0].unitig_id
        modified = dict(truth)
        modified[first_uid] = "unclassified"
        write_node_truth(outdir, modified)
        reloaded = load_node_truth(outdir)
        assert first_uid not in reloaded


def test_ridge_permutation_importance_signal_vs_noise_kills_mutations() -> None:
    """#198 B5: informative colour gets positive importance, noise gets ~0, namespace aggregates signal."""
    rng = np.random.default_rng(7)
    n = 60
    informative = (np.arange(n) % 2).astype(np.float64)
    noise = rng.integers(0, 2, size=n).astype(np.float64)
    x = np.column_stack([informative, noise])
    y = informative.copy()  # exact error indicator correlated with col 0

    by_color, by_ns = _ridge_permutation_importance(
        x, y, ["sig:a", "noise:b"], ["sig", "noise"], n_repeats=15, seed=0
    )
    assert by_color["sig:a"] > 0.25
    assert by_color["noise:b"] < 0.05
    assert by_color["sig:a"] > by_color["noise:b"] * 5.0
    assert by_ns["sig"] > 0.25
    assert by_ns["noise"] < 0.05


def test_colour_feature_importance_fails_explicitly_when_truth_missing(tmp_path: Path) -> None:
    """Missing ground_truth/node_truth.tsv raises ContractError instead of imputing zeros (#198)."""
    outdir = tmp_path / "bubble_strain_2"
    build("bubble_strain_2", outdir=outdir)
    cdbg = load_bench_cdbg(outdir)
    preds = {u.unitig_id: "strain_a" for u in cdbg.unitigs}
    with pytest.raises(ContractError, match="missing node truth file"):
        compute_colour_feature_importance(outdir, node_predictions=preds)
