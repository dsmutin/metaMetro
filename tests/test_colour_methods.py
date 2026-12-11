"""Mandatory checks for stacked colourings, composition, decaying, and classifiers."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from metametro.bench import load_bench_cdbg, namespaces_for
from metametro.bench.build import build
from metametro.bench.colourings import listed_colourings, registered_names
from metametro.bench.data.universal.catalog import classifier_pin
from metametro.bench.registry import resolve
from metametro.contracts.classifiers import colour_from_calls, parse_kaiju_output, parse_kraken2_output
from metametro.contracts.colour_filter import filter_colours
from metametro.contracts.colouring import colour_by_reads, paint_namespace
from metametro.contracts.composition import colour_by_composition, kmeans_onehot
from metametro.contracts.decaying import colour_decaying, decaying_distributions
from metametro.errors import ContractError
from metametro.formats.cfa.io import load_cfa
from metametro.formats.cfa.model import CfaGraph

pytestmark = pytest.mark.mandatory


def _tiny() -> CfaGraph:
    return CfaGraph(
        metadata={"schema_version": "1.0", "graph_id": "tiny", "graph_type": "de_bruijn", "k": 3},
        sequences={"a": "ACG", "b": "CGT"},
        nodes=[{"node_id": "a"}, {"node_id": "b"}],
        edges=[{"edge_id": "e", "source": "a", "target": "b"}],
        node_header=["node_id"],
        edge_header=["edge_id", "source", "target"],
    )


def test_registry_lists_migrated_colourings() -> None:
    names = registered_names()
    assert names[0] == "as_built"
    assert names[-1] == "decaying"
    listed = {name: (namespace, auto) for name, namespace, auto in listed_colourings()}
    assert listed["composition_kmeans"] == ("composition", True)
    assert listed["kraken2"] == ("kraken2", True)
    assert listed["kaiju"] == ("kaiju", True)
    assert listed["read_accession"] == ("accession", False)


def test_paint_namespace_does_not_reuse_ids() -> None:
    graph = paint_namespace(_tiny(), {"a": ["taxon_1"], "b": ["taxon_2"]}, {"e": ["taxon_1"]}, namespace="taxon")
    merged = colour_by_reads(graph, [("r1", "s0", "ACG")], ["s0"], min_edge_kmer_density=1, operation="merge")
    namespaces = {row["namespace"] for row in merged.colors or []}
    assert namespaces == {"taxon", "sample"}
    ids = [int(row["color_id"]) for row in merged.colors or []]
    assert len(ids) == len(set(ids))


def test_composition_clusters_are_not_genome_ids() -> None:
    coloured = colour_by_composition(_tiny(), n_clusters=2, seed=0, operation="replace")
    assert {row["namespace"] for row in coloured.colors or []} == {"composition"}
    values = {row["value"] for row in coloured.colors or []}
    assert values <= {"cluster_0", "cluster_1"}
    onehot = kmeans_onehot(np.array([[0.0, 1.0], [1.0, 0.0], [0.1, 0.9]], dtype=np.float64), n_clusters=2, seed=0)
    assert onehot.dtype == np.uint8
    assert onehot.shape[1] == 2


def test_decaying_spreads_to_a_neighbour() -> None:
    graph = paint_namespace(_tiny(), {"a": ["red"], "b": []}, {"e": []}, namespace="mark", operation="replace")
    leaked = decaying_distributions({"a": {0: 1.0}, "b": {}}, [{"source": "a", "target": "b", "weight": 1.0}], decay=0.5, iterations=1)
    assert leaked["a"][0] == pytest.approx(1.0)
    coloured = colour_decaying(graph, decay=0.5, iterations=2, threshold=0.2)
    decaying = {row["value"] for row in coloured.colors or [] if row["namespace"] == "decaying"}
    assert "red" in decaying


def test_kraken_and_kaiju_parsers_drop_unclassified(tmp_path: Path) -> None:
    kraken = tmp_path / "k.tsv"
    kraken.write_text("C\ta\t562\t3\t562:10 0:1\nU\tb\t0\t3\t0:3\n", encoding="utf-8")
    kaiju = tmp_path / "j.tsv"
    kaiju.write_text("C\ta\t562\nU\tb\t0\n", encoding="utf-8")
    assert parse_kraken2_output(kraken)["a"] == [562]
    assert parse_kraken2_output(kraken)["b"] == []
    assert parse_kaiju_output(kaiju) == {"a": [562], "b": []}
    coloured = colour_from_calls(_tiny(), {"a": [562], "b": []}, namespace="kraken2", operation="replace")
    assert any(row["value"] == "562" and row["namespace"] == "kraken2" for row in coloured.colors or [])


def test_empty_classifier_output_is_an_error(tmp_path: Path) -> None:
    empty = tmp_path / "empty.tsv"
    empty.write_text("", encoding="utf-8")
    with pytest.raises(ContractError, match="empty Kraken2"):
        parse_kraken2_output(empty)


def test_half_classifier_pin_is_the_parent() -> None:
    half = resolve("4domain_family_100_half")
    parent = resolve("4domain_family_100")
    assert classifier_pin(half) == classifier_pin(parent)
    assert half.parent == parent.name


def test_inprocess_build_stacks_composition_and_decaying(tmp_path: Path) -> None:
    result = build("bubble_strain_2", outdir=tmp_path / "out")
    assert "as_built" in result.colourings
    assert "composition_kmeans" in result.colourings
    assert "decaying" in result.colourings
    assert "read_accession" not in result.colourings
    cfa = load_cfa(result.outdir / "cfa")
    namespaces = {row["namespace"] for row in cfa.colors or []}
    assert "taxon" not in namespaces
    assert "composition" in namespaces
    assert "decaying" in namespaces
    selected = filter_colours(cfa, namespaces=("decaying", "composition"))
    kept = {row["namespace"] for row in selected.colors or []}
    assert kept == {"decaying", "composition"}
    cdbg = load_bench_cdbg(result.outdir, namespaces=namespaces_for(("composition_kmeans",)))
    assert all(int(row["color_id"]) in {int(item["color_id"]) for item in cdbg.colors or []} for row in cdbg.colors or [])
    assert {row["namespace"] for row in cdbg.colors or []} == {"composition"}


def test_read_accession_is_explicit(tmp_path: Path) -> None:
    result = build("bubble_reads_2", outdir=tmp_path / "reads", colourings=("as_built", "read_depth"))
    cfa = load_cfa(result.outdir / "cfa")
    namespaces = {row["namespace"] for row in cfa.colors or []}
    assert "sample" in namespaces
    assert "accession" not in namespaces
    assert "strain_A" not in (result.outdir / "cfa" / "colors.tsv").read_text(encoding="utf-8")


def test_composition_layer_is_paragvae_fallback_kmeans(tmp_path: Path) -> None:
    """The ``composition`` layer equals ParaGVAE's fallback k-means on the same CGT.

    Reference from ParaGVAE 0.7.6 (d18a497), copied here without importing paragvae.
    src/paragvae/study.py:140-142
        stored = np.asarray(graph.cgt.node_colors)
        if stored.ndim != 2 or stored.shape[1] == 0:
            stored = composition_colors(graph.raw_features, n_colors=8, seed=0)
    src/paragvae/graphs.py:217-219
        from metametro.contracts.composition import kmeans_onehot
        return kmeans_onehot(features, n_clusters=n_colors, seed=seed)
    src/paragvae/completion.py:106 and 114 (a MetaMetro bench CGT)
        features = np.asarray(cgt.node_features, dtype=np.float32)
        raw_features=features.copy(),
    """
    from metametro.formats.cdbg.io import load_cdbg
    from metametro.formats.cgt.io import load_cgt

    result = build("bubble_strain_3_n50", outdir=tmp_path / "out")
    assert "composition_kmeans" in result.colourings
    cgt = load_cgt(result.outdir / "cgt")
    raw_features = np.asarray(cgt.node_features, dtype=np.float32).copy()
    reference = kmeans_onehot(raw_features, n_clusters=8, seed=0)
    assert reference.shape[1] > 2
    colours = load_bench_cdbg(result.outdir).colors or []
    ids = sorted(int(row["color_id"]) for row in colours if row["namespace"] == "composition")
    values = {int(row["color_id"]): row["value"] for row in colours}
    assert [values[color_id] for color_id in ids] == [f"cluster_{index}" for index in range(len(ids))]
    columns = [list(cgt.color_ids).index(color_id) for color_id in ids]
    layer = np.asarray(cgt.node_colors)[:, columns]
    assert np.array_equal(layer, reference)
    cdbg = load_cdbg(result.outdir / "cdbg")
    assert len(cdbg.unitigs) == reference.shape[0]


def test_composition_params_passed_through_build_and_cli(tmp_path: Path) -> None:
    """``composition_k`` and ``composition_n_clusters`` reach ``BuildContext`` from ``build()`` and CLI."""
    from metametro.bench import build
    from metametro.bench.cli import main as benchbuild_main
    from metametro.formats.cfa.io import load_cfa
    from metametro.tables import read_yaml

    res_api = build(
        "bubble_strain_2",
        outdir=tmp_path / "api",
        colourings=("composition_kmeans",),
        composition_k=3,
        composition_n_clusters=2,
    )
    manifest_api = read_yaml(res_api.outdir / "manifest.yaml")
    assert manifest_api["features"]["kmer_k"] == 3
    cfa_api = load_cfa(res_api.outdir / "cfa")
    comp_values = {row["value"] for row in (cfa_api.colors or []) if row["namespace"] == "composition"}
    assert 1 <= len(comp_values) <= 2

    rc = benchbuild_main(
        [
            "bubble_strain_2",
            "--outdir",
            str(tmp_path / "cli"),
            "--colouring",
            "composition_kmeans",
            "--composition-k",
            "3",
            "--composition-n-clusters",
            "2",
        ]
    )
    assert rc == 0
    manifest_cli = read_yaml(tmp_path / "cli" / "manifest.yaml")
    assert manifest_cli["features"]["kmer_k"] == 3
    assert manifest_cli["identity"] == manifest_api["identity"]


def test_composition_params_validation(tmp_path: Path) -> None:
    """Invalid ``composition_k`` or ``composition_n_clusters`` raises ``ContractError`` before writing."""
    from metametro.bench import build

    with pytest.raises(ContractError, match="composition_k"):
        build("bubble_strain_2", outdir=tmp_path / "bad_k", composition_k=0)
    with pytest.raises(ContractError, match="composition_n_clusters"):
        build("bubble_strain_2", outdir=tmp_path / "bad_c", composition_n_clusters=1)


def test_composition_kmeans_unitig_shorter_than_k() -> None:
    """A unitig shorter than ``k`` gets a zero k-mer vector and ``composition_kmeans`` stays deterministic."""
    from metametro.bench.colourings import BuildContext, applicable
    from metametro.contracts.composition import canonical_kmer_index, kmer_vector
    from metametro.formats.cfa.model import CfaGraph

    idx = canonical_kmer_index(4)
    assert float(kmer_vector("ACG", 4, idx).sum()) == 0.0

    graph = CfaGraph(
        metadata={"schema_version": "1.0", "graph_id": "short_u", "graph_type": "generic"},
        sequences={"u_short": "ACG", "u_long1": "ACGTACGTACGT", "u_long2": "GGGGCCCCAAAA"},
        nodes=[{"node_id": nid} for nid in ("u_short", "u_long1", "u_long2")],
        edges=[
            {"edge_id": "e1", "source": "u_short", "target": "u_long1"},
            {"edge_id": "e2", "source": "u_long1", "target": "u_long2"},
        ],
        node_header=["node_id"],
        edge_header=["edge_id", "source", "target"],
    )
    ctx = BuildContext(selected=("composition_kmeans",), composition_k=4, composition_n_clusters=2)
    chosen = applicable(graph, ctx)
    assert [c.name for c in chosen] == ["composition_kmeans"]
    coloured = chosen[0].apply(graph, ctx)
    assert [row["node_id"] for row in coloured.nodes] == ["u_short", "u_long1", "u_long2"]
    assert [row["edge_id"] for row in coloured.edges] == ["e1", "e2"]
    comp_colors = [row for row in (coloured.colors or []) if row["namespace"] == "composition"]
    assert comp_colors
    # Determinism check
    coloured2 = chosen[0].apply(graph, ctx)
    assert coloured2.nodes == coloured.nodes and coloured2.colors == coloured.colors
