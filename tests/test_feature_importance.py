"""Mandatory tests for universal colour feature importance (#198)."""

from __future__ import annotations

from pathlib import Path

import pytest

from metametro.bench import build, load_bench_cdbg, load_bench_cfa, load_bench_cgt_with_labels
from metametro.bench.leakage import assert_no_target_leak
from metametro.bench.scoring.feature_importance.universal import (
    build_bench_truth_tables,
    compute_colour_feature_importance,
    write_colour_importance,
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

    report = compute_colour_feature_importance(
        outdir,
        node_predictions=node_preds,
        edge_predictions=edge_preds,
        node_class_names=cgt.metadata["node_class_names"],
        n_repeats=5,
        seed=0,
    )
    assert report.n_nodes == len(cdbg.unitigs)
    assert report.n_edges == len(cdbg.links)
    assert "read_accession" in report.excluded_namespaces
    assert "taxon" in report.excluded_namespaces
    assert set(report.node_by_namespace).isdisjoint({"taxon", "genome", "read_accession", "accession"})

    tsv = write_colour_importance(report, tmp_path / "importance.tsv")
    assert tsv.is_file()
    assert "level	feature	importance" in tsv.read_text(encoding="utf-8")


def test_colour_feature_importance_fails_explicitly_when_truth_missing(tmp_path: Path) -> None:
    """Missing ground_truth/node_truth.tsv raises ContractError instead of imputing zeros (#198)."""
    outdir = tmp_path / "bubble_strain_2"
    build("bubble_strain_2", outdir=outdir)
    cdbg = load_bench_cdbg(outdir)
    preds = {u.unitig_id: "strain_a" for u in cdbg.unitigs}
    with pytest.raises(ContractError, match="missing node truth file"):
        compute_colour_feature_importance(outdir, node_predictions=preds)
