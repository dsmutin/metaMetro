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
    load_edge_truth,
    load_node_truth,
    write_colour_importance,
    write_node_truth,
)
from metametro.bench.scoring.feature_importance.universal.colour_importance import (
    _read_fasta_records,
    _revcomp,
    _ridge_permutation_importance,
)
from metametro.contracts.ds import run_ds
from metametro.errors import ContractError
from metametro.formats.cdbg import Cdbg, Link, NodeMap, Unitig, dump_cdbg
from metametro.formats.cfa import dump_cfa
from metametro.formats.cgt.predictions import GraphPrediction, predictions_from_ds
from metametro.tables import write_tsv

pytestmark = pytest.mark.mandatory


def _make_node_pred(dense_id: int, unitig, pred_class: int) -> GraphPrediction:
    return GraphPrediction(
        dense_id=dense_id,
        source_id=unitig.unitig_id,
        cfa_ids=tuple(unitig.members),
        predicted_class=int(pred_class),
        probability=1.0,
        confidence=1.0,
        model_id="oracle",
        model_version="0.0",
        target="node",
    )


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
    edge_truth = load_edge_truth(outdir)
    # All bubble_strain_2 edges share at least one strain label with the shared flanks -> same_truth == 1.
    assert all(val == 1 for val in edge_truth.values())
    edge_preds_perfect = {lk.link_id: edge_truth[lk.link_id] for lk in cdbg.links}
    edge_preds_wrong = {lk.link_id: 1 - edge_truth[lk.link_id] for lk in cdbg.links}

    # Explicit node_class_names and inferred (omitted) node_class_names must agree (#198 B4).
    report_explicit = compute_colour_feature_importance(
        outdir,
        node_predictions=node_preds,
        edge_predictions=edge_preds_perfect,
        node_class_names=cgt.metadata["node_class_names"],
        n_repeats=5,
        seed=0,
    )
    report_inferred = compute_colour_feature_importance(
        outdir,
        node_predictions=node_preds,
        edge_predictions=edge_preds_wrong,
        n_repeats=5,
        seed=0,
    )
    assert report_explicit.n_nodes == len(cdbg.unitigs)
    assert report_inferred.n_nodes == report_explicit.n_nodes
    assert report_inferred.node_by_namespace == pytest.approx(report_explicit.node_by_namespace, abs=1e-9)
    assert report_explicit.n_edges == len(cdbg.links)
    assert report_explicit.edge_error_rate == pytest.approx(0.0)
    assert report_inferred.edge_error_rate == pytest.approx(1.0)
    assert "read_accession" in report_explicit.excluded_namespaces
    assert "taxon" in report_explicit.excluded_namespaces
    assert set(report_explicit.node_by_namespace).isdisjoint({"taxon", "genome", "read_accession", "accession"})

    # Perfect multi-label GraphPrediction (including class 2) without node_class_names -> 0 errors (#198 B4).
    perfect_preds = [_make_node_pred(i, u, int(cgt.node_labels[i])) for i, u in enumerate(cdbg.unitigs)]
    report_perfect = compute_colour_feature_importance(outdir, node_predictions=perfect_preds, n_repeats=5, seed=0)
    assert report_perfect.node_error_rate == pytest.approx(0.0)
    assert all(val == pytest.approx(0.0) for val in report_perfect.node_by_namespace.values())

    tsv = write_colour_importance(report_explicit, tmp_path / "importance.tsv")
    assert tsv.is_file()
    assert "level\tfeature\timportance" in tsv.read_text(encoding="utf-8")


def test_colour_feature_importance_excludes_bench_gold_and_detects_leakage(tmp_path: Path) -> None:
    """#198 B1 & B4: mock_bubble gold namespace genome is excluded, CFA leakage raises, digest errors propagate."""
    outdir = tmp_path / "mock_bubble"
    build("mock_bubble", outdir=outdir)
    build_bench_truth_tables(outdir)
    cdbg = load_bench_cdbg(outdir)
    cgt = load_bench_cgt_with_labels(outdir)
    truth = load_node_truth(outdir)
    # u000004 is unclassified -> omitted from node_truth and its incident edges omitted from edge_truth (#198 B3, kills M22).
    assert len(truth) == 3
    assert len(load_edge_truth(outdir)) == 2
    assert all(v not in {"unclassified", "unlabelled"} for v in truth.values())

    # CFA member id alias resolution (#198 B2).
    cfa_keyed_preds = {u.members[0]: truth[u.unitig_id] for u in cdbg.unitigs if u.unitig_id in truth}
    report = compute_colour_feature_importance(outdir, node_predictions=cfa_keyed_preds, n_repeats=5, seed=0)
    assert "genome" in report.excluded_namespaces
    assert "genome" not in report.node_by_namespace
    assert all(not k.startswith("genome:") for k in report.node_by_color)
    assert report.node_error_rate == pytest.approx(0.0)

    # Perfect GraphPrediction without node_class_names on mock_bubble (where index 0 is unclassified, #198 B4).
    perfect_gp = [_make_node_pred(i, u, int(cgt.node_labels[i])) for i, u in enumerate(cdbg.unitigs)]
    report_gp = compute_colour_feature_importance(outdir, node_predictions=perfect_gp, n_repeats=5, seed=0)
    assert report_gp.n_nodes == 3
    assert report_gp.node_error_rate == pytest.approx(0.0)

    # Injecting bench gold namespace ``genome`` into CFA must raise ContractError (#198 B1, kills M03c & M15).
    cfa = load_bench_cfa(outdir)
    cfa.colors.append({"color_id": "99", "namespace": "genome", "value": "genome_001"})
    dump_cfa(cfa, outdir / "cfa")
    with pytest.raises(ContractError, match="target leaked"):
        compute_colour_feature_importance(outdir, node_predictions=cfa_keyed_preds, n_repeats=3, seed=0)

    # Tampering with sealed ground_truth must propagate digest ContractError instead of falling back (#198 N1).
    genome_nodes = outdir / "ground_truth" / "genome_nodes.tsv"
    genome_nodes.write_text(genome_nodes.read_text(encoding="utf-8") + "tampered\tgenome_001\n", encoding="utf-8")
    with pytest.raises(ContractError):
        compute_colour_feature_importance(outdir, node_predictions=cfa_keyed_preds, n_repeats=3, seed=0)


def test_colour_feature_importance_read_bench_multi_genome_and_sentinel_filtering(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """#198 B2 & B3: read bench assigns all matching genomes to shared unitigs; sentinels stripped in all 3 layers."""
    outdir = tmp_path / "synthetic_reads_2"
    build("synthetic_reads_2", outdir=outdir)
    node_truth_path, edge_truth_path = build_bench_truth_tables(outdir)
    assert node_truth_path.is_file()
    assert edge_truth_path.is_file()
    truth = load_node_truth(outdir)
    assert len(truth) == 7
    # Shared unitigs between genome_001 and genome_002 must carry both genomes (#198 N2).
    assert any(v == "genome_001,genome_002" for v in truth.values())
    assert all("unclassified" not in v and "unlabelled" not in v for v in truth.values())

    # Check write_node_truth strips composite sentinels.
    cdbg = load_bench_cdbg(outdir)
    u0, u1, u2 = cdbg.unitigs[0].unitig_id, cdbg.unitigs[1].unitig_id, cdbg.unitigs[2].unitig_id
    write_node_truth(
        outdir,
        {u0: "unclassified", u1: "genome_002,unclassified", u2: "unlabelled,genome_001"},
    )
    reloaded = load_node_truth(outdir)
    assert u0 not in reloaded
    assert reloaded[u1] == "genome_002"
    assert reloaded[u2] == "genome_001"

    # Write raw TSV bypassing write_node_truth -> load_node_truth must still strip sentinels (kills M23).
    write_tsv(
        node_truth_path,
        ["node_id", "truth_label"],
        [
            {"node_id": u0, "truth_label": "unclassified"},
            {"node_id": u1, "truth_label": "genome_002,unclassified"},
            {"node_id": u2, "truth_label": "unlabelled,10665"},
        ],
    )
    reloaded_raw = load_node_truth(outdir)
    assert u0 not in reloaded_raw
    assert reloaded_raw[u1] == "genome_002"
    assert reloaded_raw[u2] == "10665"

    # Bypass load_node_truth -> compute_colour_feature_importance must still strip sentinels (kills M24).
    monkeypatch.setattr(
        "metametro.bench.scoring.feature_importance.universal.colour_importance.load_node_truth",
        lambda _root, truth_dir=None: {u0: "unclassified", u1: "genome_002,unclassified"},
    )
    rep = compute_colour_feature_importance(
        outdir, node_predictions={u0: "genome_001", u1: "genome_002"}, n_repeats=3, seed=0
    )
    assert rep.n_nodes == 1
    assert rep.node_error_rate == pytest.approx(0.0)


def test_colour_feature_importance_node_edge_features_error_polarity_and_joint_ns(tmp_path: Path) -> None:
    """#198 B5: kills M04, M05, M06, M07, M11, M20, M21."""
    # Build a 16-node, 16-edge CDBG where node colours and link colours are distinct.
    n = 16
    colors = [
        {"color_id": "1", "namespace": "nsig", "value": "bad"},
        {"color_id": "2", "namespace": "nsig", "value": "ok"},
        {"color_id": "3", "namespace": "esig", "value": "bad"},
        {"color_id": "4", "namespace": "esig", "value": "ok"},
    ]
    unitigs = [
        Unitig(
            unitig_id=f"u{i:03d}",
            sequence="ACGTACGT" + ("A" if i % 2 == 0 else "C"),
            members=(f"n{i:03d}",),
            color_ids=(1,) if i % 2 == 0 else (2,),
        )
        for i in range(n)
    ]
    # Links carry esig colours (3 for i < 8, 4 for i >= 8) — uncorrelated with source unitig nsig parity!
    links = [
        Link(
            link_id=f"e{i:03d}",
            source=f"u{i:03d}",
            target=f"u{(i + 1) % n:03d}",
            orientation="++",
            overlap=4,
            color_ids=(3,) if i < n // 2 else (4,),
        )
        for i in range(n)
    ]
    mapping = [NodeMap(cfa_node_id=f"n{i:03d}", unitig_id=f"u{i:03d}", ordinal=0, length=9, color_ids=(1,) if i % 2 == 0 else (2,)) for i in range(n)]
    cdbg = Cdbg(k=8, unitigs=unitigs, links=links, mapping=mapping, colors=colors, metadata={"schema_version": "1.0", "graph_type": "de_bruijn", "k": 8})
    outdir = tmp_path / "synth_bench"
    dump_cdbg(cdbg, outdir / "cdbg")
    # Write ground_truth/taxon_nodes.tsv so build_bench_truth_tables computes same_truth 1 and 0.
    write_tsv(
        outdir / "ground_truth" / "taxon_values.tsv",
        ["taxon"],
        [{"taxon": "T1"}, {"taxon": "T2"}],
    )
    (outdir / "manifest.yaml").write_text("gold_namespaces:\n- taxon\n", encoding="utf-8")
    write_tsv(
        outdir / "ground_truth" / "taxon_nodes.tsv",
        ["node_id", "taxon"],
        [{"node_id": f"n{i:03d}", "taxon": "T1" if i < n // 2 else "T2"} for i in range(n)],
    )
    write_tsv(
        outdir / "ground_truth" / "taxon_edges.tsv",
        ["edge_id", "source", "target", "taxon"],
        [{"edge_id": f"e{i:03d}", "source": f"n{i:03d}", "target": f"n{(i + 1) % n:03d}", "taxon": "T1" if i < n // 2 else "T2"} for i in range(n)],
    )
    build_bench_truth_tables(outdir)
    et = load_edge_truth(outdir)
    # e000..e006 connect T1->T1 (same_truth=1); e007 connects T1->T2 (same_truth=0) — kills M11.
    assert et["e000"] == 1
    assert et["e007"] == 0

    # Node errors strictly on even nodes (which carry nsig:bad); kills M04 & M20.
    nt = load_node_truth(outdir)
    node_preds = {uid: ("WRONG" if i % 2 == 0 else nt[uid]) for i, uid in enumerate(sorted(nt))}
    # Edge errors strictly on e000..e007 (which carry esig:bad, distinct from source unitig); kills M05, M06 & M21.
    edge_preds = {eid: (1 - et[eid] if int(eid[1:]) < n // 2 else et[eid]) for eid in et}
    rep = compute_colour_feature_importance(
        outdir, node_predictions=node_preds, edge_predictions=edge_preds, n_repeats=15, seed=0
    )
    assert rep.node_error_rate == pytest.approx(0.5)
    assert rep.edge_error_rate == pytest.approx(0.5)
    assert rep.node_by_namespace["nsig"] > 0.15
    assert rep.edge_by_namespace["esig"] > 0.15
    assert rep.edge_by_namespace["esig"] > rep.edge_by_namespace.get("nsig", 0.0) * 5.0

    # All-correct predictions give 0.0 error rate (kills M04 & M05 error inversion).
    rep_zero = compute_colour_feature_importance(
        outdir, node_predictions=nt, edge_predictions=et, n_repeats=3, seed=0
    )
    assert rep_zero.node_error_rate == pytest.approx(0.0)
    assert rep_zero.edge_error_rate == pytest.approx(0.0)

    # Joint namespace permutation vs independent column permutation (kills M07).
    m = 200
    x1 = (np.arange(m) % 2).astype(np.float64)
    x2 = 1.0 - x1
    x_corr = np.column_stack([x1, x2])
    _, by_ns = _ridge_permutation_importance(
        x_corr, x1, ["sig:a", "sig:b"], ["sig", "sig"], n_repeats=30, seed=0
    )
    # Joint permutation yields ~0.50; independent column permutation yields ~0.375.
    assert by_ns["sig"] > 0.44


def test_unitig_alias_map_resolves_megahit_contigs_by_sequence(tmp_path: Path) -> None:
    """#198 B2: MEGAHIT k21_* contig ids in work/megahit/final.contigs.fa resolve via sequence match."""
    outdir = tmp_path / "bubble_strain_2_mh"
    build("bubble_strain_2", outdir=outdir)
    build_bench_truth_tables(outdir)
    truth = load_node_truth(outdir)
    recs = _read_fasta_records(outdir / "cdbg" / "unitigs.fna")
    mh_dir = outdir / "work" / "megahit"
    mh_dir.mkdir(parents=True, exist_ok=True)
    lines = []
    k21_preds: dict[str, str] = {}
    for idx, (uid, seq) in enumerate(recs):
        cid = f"k21_{idx}"
        # Use reverse complement on odd indices to test canonical matching.
        lines.append(f">{cid}\n{_revcomp(seq) if idx % 2 else seq}\n")
        if uid in truth:
            k21_preds[cid] = truth[uid]
    (mh_dir / "final.contigs.fa").write_text("".join(lines), encoding="utf-8")
    rep = compute_colour_feature_importance(outdir, node_predictions=k21_preds, n_repeats=3, seed=0)
    assert rep.n_nodes == len(truth)
    assert rep.node_error_rate == pytest.approx(0.0)


def test_ridge_permutation_importance_signal_vs_noise_kills_mutations() -> None:
    """#198 B5: informative colour gets positive importance, noise gets ~0, namespace aggregates signal."""
    rng = np.random.default_rng(7)
    n = 60
    informative = (np.arange(n) % 2).astype(np.float64)
    noise = rng.integers(0, 2, size=n).astype(np.float64)
    x = np.column_stack([informative, noise])
    y = informative.copy()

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
