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
    assert names[-3:] == ("decaying", "edge_average", "edge_decaying")
    listed = {name: (namespace, auto) for name, namespace, auto in listed_colourings()}
    assert listed["composition_kmeans"] == ("composition", True)
    assert listed["kraken2"] == ("kraken2", True)
    assert listed["kaiju"] == ("kaiju", True)
    assert listed["metax"] == ("metax", True)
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

    for bad_k in (0, 7, True, 3.5, "3"):
        with pytest.raises(ContractError, match="composition_k"):
            build("bubble_strain_2", outdir=tmp_path / f"bad_k_{bad_k}", composition_k=bad_k)  # type: ignore[arg-type]
    for bad_c in (1, False, 2.5, "2"):
        with pytest.raises(ContractError, match="composition_n_clusters"):
            build("bubble_strain_2", outdir=tmp_path / f"bad_c_{bad_c}", composition_n_clusters=bad_c)  # type: ignore[arg-type]

    default_res = build("bubble_strain_2", outdir=tmp_path / "def", colourings=("composition_kmeans",))
    k3_res = build("bubble_strain_2", outdir=tmp_path / "k3", colourings=("composition_kmeans",), composition_k=3)
    c2_res = build(
        "bubble_strain_2", outdir=tmp_path / "c2", colourings=("composition_kmeans",), composition_n_clusters=2
    )
    assert k3_res.identity != default_res.identity
    assert c2_res.identity != default_res.identity
    from metametro.tables import read_yaml

    assert read_yaml(c2_res.outdir / "manifest.yaml")["composition_n_clusters"] == 2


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


def test_gfa_to_cfa_reads_dp_and_kc_coverage_tags(tmp_path: Path) -> None:
    """``gfa_to_cfa`` reads ``dp`` (depth) and ``KC`` (kmer_count) tags without altering tagless GFAs."""
    from metametro.contracts.assembly import gfa_to_cfa

    gfa_dp = tmp_path / "dp.gfa"
    gfa_dp.write_text("H\tVN:Z:1.0\nS\ts1\tACGTACGT\tdp:f:12.5\nS\ts2\tTGCATGCA\tdp:f:30.0\nL\ts1\t+\ts2\t+\t0M\n", encoding="utf-8")
    cfa_dp = gfa_to_cfa(gfa_dp, graph_id="dp")
    assert "coverage" in cfa_dp.node_header
    assert cfa_dp.metadata["source"]["coverage_unit"] == "depth"
    assert [row["coverage"] for row in cfa_dp.nodes] == ["12.5", "30.0"]

    gfa_kc = tmp_path / "kc.gfa"
    gfa_kc.write_text("H\tVN:Z:1.0\nS\ts1\tACGTACGT\tKC:i:400\nS\ts2\tTGCATGCA\tKC:i:900\n", encoding="utf-8")
    cfa_kc = gfa_to_cfa(gfa_kc, graph_id="kc")
    assert cfa_kc.metadata["source"]["coverage_unit"] == "kmer_count"
    assert [row["coverage"] for row in cfa_kc.nodes] == ["400", "900"]

    gfa_plain = tmp_path / "plain.gfa"
    gfa_plain.write_text("H\tVN:Z:1.0\nS\ts1\tACGTACGT\n", encoding="utf-8")
    cfa_plain = gfa_to_cfa(gfa_plain, graph_id="plain")
    assert cfa_plain.node_header == ["node_id"]
    assert "coverage_unit" not in cfa_plain.metadata["source"]


def test_colour_by_coverage_bins_and_preserves_topology() -> None:
    """``colour_by_coverage`` bins numeric coverage deterministically without changing ids or topology."""
    from metametro.bench.colourings import BuildContext, applicable
    from metametro.contracts.coverage import colour_by_coverage
    from metametro.formats.cfa.model import CfaGraph

    graph = CfaGraph(
        metadata={"schema_version": "1.0", "graph_id": "cov", "graph_type": "repeat", "features": {"node": {"coverage": "float"}, "edge": {}}},
        sequences={"n1": "AAAA", "n2": "CCCC", "n3": "GGGG", "n4": "TTTT"},
        nodes=[
            {"node_id": "n1", "coverage": "2.0"},
            {"node_id": "n2", "coverage": "10.0"},
            {"node_id": "n3", "coverage": "50.0"},
            {"node_id": "n4", "coverage": "200.0"},
        ],
        edges=[
            {"edge_id": "e1", "source": "n1", "target": "n2"},
            {"edge_id": "e2", "source": "n2", "target": "n3"},
            {"edge_id": "e3", "source": "n3", "target": "n4"},
        ],
        node_header=["node_id", "coverage"],
        edge_header=["edge_id", "source", "target"],
    )
    coloured = colour_by_coverage(graph, n_bins=4, operation="replace")
    assert [row["node_id"] for row in coloured.nodes] == ["n1", "n2", "n3", "n4"]
    assert [row["edge_id"] for row in coloured.edges] == ["e1", "e2", "e3"]
    assert coloured.sequences == graph.sequences
    cov_colors = [row for row in (coloured.colors or []) if row["namespace"] == "coverage"]
    assert len(cov_colors) == 4
    # Registered in bench colourings as explicit colouring
    ctx = BuildContext(selected=("coverage",))
    chosen = applicable(graph, ctx)
    assert [c.name for c in chosen] == ["coverage"]
    via_reg = chosen[0].apply(graph, ctx)
    assert via_reg.nodes == coloured.nodes and via_reg.colors == coloured.colors


def test_benchbuild_lists_coverage_colouring(capsys: pytest.CaptureFixture[str]) -> None:
    """``metametro benchbuild --list-colourings`` lists ``coverage`` as explicit."""
    from metametro.bench.cli import main as benchbuild_main

    assert benchbuild_main(["--list-colourings"]) == 0
    out = capsys.readouterr().out
    assert "coverage\tcoverage\texplicit" in out


def test_entropy_colouring_bins_and_preserves_topology(tmp_path: Path) -> None:
    """``colour_by_entropy`` is registered before ``decaying``, deterministic, and works via ``build()``."""
    from metametro.bench import build
    from metametro.contracts.entropy import colour_by_entropy, sequence_entropy
    from metametro.formats.cfa.io import load_cfa
    from metametro.formats.cfa.model import CfaGraph

    names = registered_names()
    assert names.index("entropy") < names.index("decaying")
    assert sequence_entropy("AAAAAA") == pytest.approx(0.0)
    assert sequence_entropy("ACGTACGT") == pytest.approx(2.0)

    graph = CfaGraph(
        metadata={"schema_version": "1.0", "graph_id": "ent", "graph_type": "generic"},
        sequences={"n1": "AAAAAAAA", "n2": "AAAACCCC", "n3": "AAACCCGG", "n4": "ACGTACGT"},
        nodes=[{"node_id": nid} for nid in ("n1", "n2", "n3", "n4")],
        edges=[{"edge_id": "e1", "source": "n1", "target": "n2"}],
        node_header=["node_id"],
        edge_header=["edge_id", "source", "target"],
    )
    coloured = colour_by_entropy(graph, n_bins=4, operation="replace")
    assert [row["node_id"] for row in coloured.nodes] == ["n1", "n2", "n3", "n4"]
    assert [row["edge_id"] for row in coloured.edges] == ["e1"]
    assert coloured.sequences == graph.sequences
    ent_colors = [row for row in (coloured.colors or []) if row["namespace"] == "entropy"]
    assert len(ent_colors) == 4
    coloured2 = colour_by_entropy(graph, n_bins=4, operation="replace")
    assert coloured2.nodes == coloured.nodes and coloured2.colors == coloured.colors

    res = build("bubble_strain_2", outdir=tmp_path / "ent", colourings=("entropy",))
    assert "entropy" in res.colourings
    cfa = load_cfa(res.outdir / "cfa")
    assert any(row["namespace"] == "entropy" for row in (cfa.colors or []))


def test_edge_colouring_average_and_intersection_modes() -> None:
    """``colour_edges_by_averaging`` supports average (>=threshold, no argmax) and intersection, never reads gold."""
    from metametro.contracts.colouring import paint_namespace
    from metametro.contracts.edge_colouring import colour_edges_by_averaging
    from metametro.formats.cfa.model import CfaGraph
    from metametro.formats.cfa.validator import parse_color_set

    base = CfaGraph(
        metadata={"schema_version": "1.0", "graph_id": "ec", "graph_type": "generic"},
        sequences={"u": "AAAA", "v": "CCCC", "w": "GGGG"},
        nodes=[{"node_id": "u"}, {"node_id": "v"}, {"node_id": "w"}],
        edges=[
            {"edge_id": "e_uv", "source": "u", "target": "v"},
            {"edge_id": "e_vw", "source": "v", "target": "w"},
        ],
        node_header=["node_id"],
        edge_header=["edge_id", "source", "target"],
    )
    # u={c0, c1}, v={c0}, w={} -> average on e_uv: c0=0.75, c1=0.25 -> only c0; on e_vw: c0=0.5 -> c0
    coloured = paint_namespace(base, {"u": ["c0", "c1"], "v": ["c0"], "w": []}, {"e_uv": [], "e_vw": []}, namespace="composition")
    nodes_before = [dict(r) for r in coloured.nodes]

    avg = colour_edges_by_averaging(coloured, source="composition", mode="average", threshold=0.5)
    assert avg.nodes == nodes_before
    id_val = {int(r["color_id"]): r["value"] for r in (avg.colors or []) if r["namespace"] == "edge_average"}
    edge_map = {r["edge_id"]: [id_val[c] for c in parse_color_set(r.get("color_set", "")) if c in id_val] for r in avg.edges}
    assert edge_map == {"e_uv": ["composition:c0"], "e_vw": ["composition:c0"]}

    # With threshold=0.8 neither edge reaches 0.8 -> empty (no argmax fallback)
    strict = colour_edges_by_averaging(coloured, source="composition", mode="average", threshold=0.8)
    id_val_s = {int(r["color_id"]): r["value"] for r in (strict.colors or []) if r["namespace"] == "edge_average"}
    edge_map_s = {r["edge_id"]: [id_val_s[c] for c in parse_color_set(r.get("color_set", "")) if c in id_val_s] for r in strict.edges}
    assert edge_map_s == {"e_uv": [], "e_vw": []}

    # Intersection mode: e_uv -> c0, e_vw -> []
    inter = colour_edges_by_averaging(coloured, source="composition", mode="intersection")
    id_val_i = {int(r["color_id"]): r["value"] for r in (inter.colors or []) if r["namespace"] == "edge_average"}
    edge_map_i = {r["edge_id"]: [id_val_i[c] for c in parse_color_set(r.get("color_set", "")) if c in id_val_i] for r in inter.edges}
    assert edge_map_i == {"e_uv": ["composition:c0"], "e_vw": []}

    with pytest.raises(ContractError, match="gold"):
        colour_edges_by_averaging(coloured, source="taxon")


def test_benchbuild_edge_average_colouring(tmp_path: Path) -> None:
    """``edge_average`` runs via ``build()`` / ``--colouring edge_average`` after vertex colourings."""
    from metametro.bench import build
    from metametro.formats.cfa.io import load_cfa

    res = build("bubble_strain_2", outdir=tmp_path / "ea", colourings=("composition_kmeans", "edge_average"))
    assert res.colourings == ("composition_kmeans", "edge_average")
    cfa = load_cfa(res.outdir / "cfa")
    assert any(row["namespace"] == "edge_average" for row in (cfa.colors or []))


def test_gfa_coverage_partial_priority_and_validation(tmp_path: Path) -> None:
    """Partial GFA coverage fills '0', dp beats KC on same node, mixed dp/KC and invalid tags fail (#242)."""
    from metametro.contracts.assembly import gfa_to_cfa
    from metametro.formats.cfa.io import dump_cfa
    from metametro.formats.cfa.validator import validate_cfa

    # Partial coverage: s2 has no dp tag -> defaults to "0" (matching FASTG), validates and dumps cleanly
    partial = tmp_path / "partial.gfa"
    partial.write_text("H\tVN:Z:1.0\nS\ts1\tACGT\tdp:f:12.5\nS\ts2\tTGCA\nL\ts1\t+\ts2\t+\t0M\n", encoding="utf-8")
    g_partial = gfa_to_cfa(partial, graph_id="partial")
    validate_cfa(g_partial)
    dump_cfa(g_partial, tmp_path / "partial_cfa")
    assert {r["node_id"]: r["coverage"] for r in g_partial.nodes} == {"s1": "12.5", "s2": "0"}
    assert g_partial.metadata["source"]["coverage_unit"] == "depth"

    # Both dp and KC on the same segment: dp takes priority
    both = tmp_path / "both.gfa"
    both.write_text("H\tVN:Z:1.0\nS\ts1\tACGT\tKC:i:500\tdp:f:14.0\n", encoding="utf-8")
    g_both = gfa_to_cfa(both, graph_id="both")
    assert g_both.nodes[0]["coverage"] == "14.0"
    assert g_both.metadata["source"]["coverage_unit"] == "depth"

    # Mixed dp on s1 and only KC on s2 -> ContractError
    mixed = tmp_path / "mixed.gfa"
    mixed.write_text("H\tVN:Z:1.0\nS\ts1\tACGT\tdp:f:10.0\nS\ts2\tTGCA\tKC:i:200\n", encoding="utf-8")
    with pytest.raises(ContractError, match="mixes dp"):
        gfa_to_cfa(mixed, graph_id="mixed")

    # Invalid tags: nan, inf, negative, float in :i: tag
    for bad_tag in ("dp:f:nan", "dp:f:inf", "dp:f:-1.0", "dp:i:12.5", "KC:i:-5"):
        bad = tmp_path / "bad.gfa"
        bad.write_text(f"H\tVN:Z:1.0\nS\ts1\tACGT\t{bad_tag}\n", encoding="utf-8")
        with pytest.raises(ContractError):
            gfa_to_cfa(bad, graph_id="bad")


def test_coverage_colouring_exact_bins_edge_inheritance_and_ties() -> None:
    """``colour_by_coverage`` assigns contiguous bin_0..bin_{m-1}, inherits same-bin edges, rejects bool (#242)."""
    from metametro.contracts.coverage import colour_by_coverage
    from metametro.formats.cfa.model import CfaGraph
    from metametro.formats.cfa.validator import parse_color_set

    def _node_and_edge_bins(coloured: CfaGraph) -> tuple[dict[str, list[str]], dict[str, list[str]]]:
        id_val = {int(r["color_id"]): r["value"] for r in (coloured.colors or []) if r["namespace"] == "coverage"}
        nb = {r["node_id"]: [id_val[c] for c in parse_color_set(r.get("color_set", "")) if c in id_val] for r in coloured.nodes}
        eb = {r["edge_id"]: [id_val[c] for c in parse_color_set(r.get("color_set", "")) if c in id_val] for r in coloured.edges}
        return nb, eb

    # Ties [1, 1, 1, 10] must produce contiguous bin_0 and bin_1 (never skip bin_0)
    ties = CfaGraph(
        metadata={"schema_version": "1.0", "graph_id": "ties", "graph_type": "repeat", "features": {"node": {"coverage": "float"}, "edge": {}}},
        sequences={"n1": "AAAA", "n2": "CCCC", "n3": "GGGG", "n4": "TTTT"},
        nodes=[
            {"node_id": "n1", "coverage": "1.0"},
            {"node_id": "n2", "coverage": "1.0"},
            {"node_id": "n3", "coverage": "1.0"},
            {"node_id": "n4", "coverage": "10.0"},
        ],
        edges=[
            {"edge_id": "e_same", "source": "n1", "target": "n2"},
            {"edge_id": "e_diff", "source": "n3", "target": "n4"},
        ],
        node_header=["node_id", "coverage"],
        edge_header=["edge_id", "source", "target"],
    )
    nb, eb = _node_and_edge_bins(colour_by_coverage(ties, n_bins=4, operation="replace"))
    assert nb == {"n1": ["bin_0"], "n2": ["bin_0"], "n3": ["bin_0"], "n4": ["bin_1"]}
    assert eb == {"e_same": ["bin_0"], "e_diff": []}

    # Large n_bins (100) on 5 distinct values produces contiguous bin_0..bin_4 (never bin_99)
    five = CfaGraph(
        metadata={"schema_version": "1.0", "graph_id": "five", "graph_type": "repeat", "features": {"node": {"coverage": "float"}, "edge": {}}},
        sequences={f"n{i}": "ACGT" for i in range(5)},
        nodes=[{"node_id": f"n{i}", "coverage": str(float(i + 1))} for i in range(5)],
        edges=[],
        node_header=["node_id", "coverage"],
        edge_header=["edge_id", "source", "target"],
    )
    nb5, _ = _node_and_edge_bins(colour_by_coverage(five, n_bins=100, operation="replace"))
    assert [nb5[f"n{i}"][0] for i in range(5)] == [f"bin_{i}" for i in range(5)]

    with pytest.raises(ContractError, match="integer"):
        colour_by_coverage(ties, n_bins=True)


def test_composition_params_identity_manifest_and_build_all_mismatch(tmp_path: Path) -> None:
    """Non-default composition_k/n_clusters split identity, record in manifest, and build_all checks built dirs only (#316)."""
    import importlib

    build_mod = importlib.import_module("metametro.bench.build")
    build, build_all = build_mod.build, build_mod.build_all
    from metametro.tables import read_yaml

    r4 = build("bubble_strain_2", outdir=tmp_path / "k4", composition_k=4, composition_n_clusters=8)
    r3 = build("bubble_strain_2", outdir=tmp_path / "k3", composition_k=3, composition_n_clusters=4)
    assert r4.identity != r3.identity
    m3 = read_yaml(r3.outdir / "manifest.yaml")
    assert m3["features"]["kmer_k"] == 3
    assert m3["composition_n_clusters"] == 4

    # build_all with contract-only community dirs + built inprocess dirs works on repeat with same params
    root = tmp_path / "all_root"
    first = build_all(root=root, composition_k=3, composition_n_clusters=4)
    assert any(r.status == "contract" for r in first)
    second = build_all(root=root, composition_k=3, composition_n_clusters=4)
    assert all(r.status == "present" for r in second)

    # Repeating build_all with default params against a k=3 built root raises ContractError (N3)
    with pytest.raises(ContractError, match="kmer_k=3"):
        build_all(root=root)

    # Mismatched n_clusters reports actual existing n_clusters=4 (N2)
    with pytest.raises(ContractError, match="composition_n_clusters=4"):
        build_all(root=root, composition_k=3, composition_n_clusters=6)


def test_quantile_ties_at_minimum_for_entropy_and_coverage() -> None:
    """Both min-ties and max-ties split cleanly into contiguous bins for entropy and coverage (E1, G4)."""
    from metametro.contracts.coverage import colour_by_coverage
    from metametro.contracts.entropy import colour_by_entropy
    from metametro.formats.cfa.model import CfaGraph
    from metametro.formats.cfa.validator import parse_color_set

    def _bins(graph: CfaGraph, ns: str) -> list[str]:
        id_map = {int(r["color_id"]): r["value"] for r in (graph.colors or []) if r["namespace"] == ns}
        return [id_map[parse_color_set(r["color_set"])[0]] for r in graph.nodes]

    # Entropy cases: AAAA -> 0.0 bits, ACGT -> 2.0 bits
    for seqs, nb, expected in [
        (["AAAA", "AAAA", "ACGT"], 2, ["bin_0", "bin_0", "bin_1"]),
        (["AAAA"] * 6 + ["ACGT"], 4, ["bin_0"] * 6 + ["bin_1"]),
        (["AAAA", "ACGT", "ACGT"], 2, ["bin_0", "bin_1", "bin_1"]),
        (["AAAA"] + ["ACGT"] * 4, 4, ["bin_0"] + ["bin_1"] * 4),
    ]:
        g = CfaGraph(
            metadata={"schema_version": "1.0", "graph_id": "ent_ties", "graph_type": "generic"},
            sequences={f"n{i}": s for i, s in enumerate(seqs)},
            nodes=[{"node_id": f"n{i}"} for i in range(len(seqs))],
            edges=[],
            node_header=["node_id"],
            edge_header=["edge_id", "source", "target"],
        )
        assert _bins(colour_by_entropy(g, n_bins=nb, operation="replace"), "entropy") == expected

    # Coverage cases: min-ties and max-ties
    for covs, nb, expected in [
        ([0, 0, 2], 2, ["bin_0", "bin_0", "bin_1"]),
        ([0, 0, 0, 0, 0, 0, 1], 4, ["bin_0"] * 6 + ["bin_1"]),
        ([0, 2, 2], 2, ["bin_0", "bin_1", "bin_1"]),
        ([0, 2, 2, 2, 2], 4, ["bin_0"] + ["bin_1"] * 4),
    ]:
        g = CfaGraph(
            metadata={"schema_version": "1.0", "graph_id": "cov_ties", "graph_type": "repeat", "features": {"node": {"coverage": "float"}, "edge": {}}},
            sequences={f"n{i}": "ACGT" for i in range(len(covs))},
            nodes=[{"node_id": f"n{i}", "coverage": str(v)} for i, v in enumerate(covs)],
            edges=[],
            node_header=["node_id", "coverage"],
            edge_header=["edge_id", "source", "target"],
        )
        assert _bins(colour_by_coverage(g, n_bins=nb, operation="replace"), "coverage") == expected


def test_registry_order_enforced_and_edge_colouring_cli_config(tmp_path: Path) -> None:
    """Explicit selections run in registry order (E2/X2), edge_colouring_mode/threshold work in build & CLI (X1), and distinct single-label endpoints tested (X3)."""
    from metametro.bench import build
    from metametro.bench.cli import main as benchbuild_main
    from metametro.contracts.colouring import paint_namespace
    from metametro.contracts.edge_colouring import colour_edges_by_averaging
    from metametro.formats.cfa.model import CfaGraph
    from metametro.formats.cfa.validator import parse_color_set
    from metametro.tables import read_yaml

    # E2: ("decaying", "entropy") still runs entropy before decaying
    r_ed = build("bubble_strain_2", outdir=tmp_path / "ed", colourings=("decaying", "entropy"))
    assert r_ed.colourings == ("entropy", "decaying")

    # X2 + X1: ("edge_average", "composition_kmeans") runs composition_kmeans first, and intersection mode is wired + recorded
    r_int = build(
        "bubble_strain_2",
        outdir=tmp_path / "ea_int",
        colourings=("edge_average", "composition_kmeans"),
        edge_colouring_mode="intersection",
    )
    assert r_int.colourings == ("composition_kmeans", "edge_average")
    m_int = read_yaml(r_int.outdir / "manifest.yaml")
    assert m_int["edge_colouring"] == {"mode": "intersection", "threshold": 0.5}

    # CLI flags --edge-colouring-mode and --edge-colouring-threshold
    cli_out = tmp_path / "ea_cli"
    rc = benchbuild_main([
        "bubble_strain_2",
        "--outdir",
        str(cli_out),
        "--colouring",
        "edge_average",
        "--colouring",
        "composition_kmeans",
        "--edge-colouring-mode",
        "average",
        "--edge-colouring-threshold",
        "0.75",
    ])
    assert rc == 0
    m_cli = read_yaml(cli_out / "manifest.yaml")
    assert m_cli["edge_colouring"] == {"mode": "average", "threshold": 0.75}
    assert r_int.identity != m_cli["identity"]

    # X3: two distinct single-label vertices u={c0}, v={c1}: mass=0.5 each -> kept at 0.5 (>=), dropped at 0.6
    g2 = CfaGraph(
        metadata={"schema_version": "1.0", "graph_id": "x3", "graph_type": "generic"},
        sequences={"u": "AAAA", "v": "CCCC"},
        nodes=[{"node_id": "u"}, {"node_id": "v"}],
        edges=[{"edge_id": "e1", "source": "u", "target": "v"}],
        node_header=["node_id"],
        edge_header=["edge_id", "source", "target"],
    )
    g2c = paint_namespace(g2, {"u": ["c0"], "v": ["c1"]}, {"e1": []}, namespace="composition")
    res_half = colour_edges_by_averaging(g2c, source="composition", mode="average", threshold=0.5)
    iv = {int(r["color_id"]): r["value"] for r in (res_half.colors or []) if r["namespace"] == "edge_average"}
    assert sorted(iv[c] for c in parse_color_set(res_half.edges[0]["color_set"]) if c in iv) == ["composition:c0", "composition:c1"]
    res_strict = colour_edges_by_averaging(g2c, source="composition", mode="average", threshold=0.6)
    iv2 = {int(r["color_id"]): r["value"] for r in (res_strict.colors or []) if r["namespace"] == "edge_average"}
    assert [iv2[c] for c in parse_color_set(res_strict.edges[0]["color_set"]) if c in iv2] == []


def test_colour_edges_by_decaying_averaging_leaks_and_preserves_nodes() -> None:
    """``edge_decaying`` leaks via ``decaying_distributions``, colours only edges, and forbids gold (#202)."""
    from metametro.contracts.colouring import paint_namespace
    from metametro.contracts.edge_colouring import colour_edges_by_decaying_averaging
    from metametro.errors import ContractError
    from metametro.formats.cfa.model import CfaGraph
    from metametro.formats.cfa.validator import parse_color_set

    # Directed chain: n1 (unlabelled) -> n2 (unlabelled) -> n3 (c0)
    # Without decaying, e1 (n1 -> n2) has no colour on either endpoint.
    # With decaying_distributions, c0 leaks backwards along source->target links:
    # n2 gets c0 from n3, then n1 gets c0 from n2, so both e1 and e2 get c0.
    base = CfaGraph(
        metadata={"schema_version": "1.0", "graph_id": "ed_chain", "graph_type": "generic"},
        sequences={"n1": "AAAA", "n2": "CCCC", "n3": "GGGG"},
        nodes=[{"node_id": "n1"}, {"node_id": "n2"}, {"node_id": "n3"}],
        edges=[
            {"edge_id": "e1", "source": "n1", "target": "n2"},
            {"edge_id": "e2", "source": "n2", "target": "n3"},
        ],
        node_header=["node_id"],
        edge_header=["edge_id", "source", "target"],
    )
    cfa = paint_namespace(base, {"n1": [], "n2": [], "n3": ["c0"]}, {"e1": [], "e2": []}, namespace="composition")
    nodes_before = [dict(r) for r in cfa.nodes]

    out = colour_edges_by_decaying_averaging(cfa, decay=0.5, iterations=4, mode="average", threshold=0.5)
    # Vertices, ids, sequences, and topology are unchanged.
    assert out.nodes == nodes_before
    assert out.sequences == cfa.sequences
    assert [(e["edge_id"], e["source"], e["target"]) for e in out.edges] == [
        ("e1", "n1", "n2"),
        ("e2", "n2", "n3"),
    ]
    id_val = {int(r["color_id"]): r["value"] for r in (out.colors or []) if r["namespace"] == "edge_decaying"}
    ebins = {
        e["edge_id"]: [id_val[c] for c in parse_color_set(e.get("color_set", "")) if c in id_val]
        for e in out.edges
    }
    assert ebins == {"e1": ["composition:c0"], "e2": ["composition:c0"]}

    # Intersection mode keeps colours with leaked mass >= threshold on both endpoints.
    inter = colour_edges_by_decaying_averaging(cfa, decay=0.5, iterations=4, mode="intersection", threshold=0.5)
    id_val_i = {int(r["color_id"]): r["value"] for r in (inter.colors or []) if r["namespace"] == "edge_decaying"}
    ebins_i = {
        e["edge_id"]: [id_val_i[c] for c in parse_color_set(e.get("color_set", "")) if c in id_val_i]
        for e in inter.edges
    }
    assert ebins_i == {"e1": ["composition:c0"], "e2": ["composition:c0"]}

    # Gold namespaces are forbidden.
    with pytest.raises(ContractError):
        colour_edges_by_decaying_averaging(cfa, source="taxon")


def test_benchbuild_edge_decaying_colouring(tmp_path: Path) -> None:
    """``edge_decaying`` is registered, runs via ``build()`` in registry order, and records metadata (#202)."""
    from metametro.bench import build
    from metametro.formats.cfa.io import load_cfa
    from metametro.tables import read_yaml

    res = build(
        "bubble_strain_2",
        outdir=tmp_path / "ed",
        colourings=("edge_decaying", "composition_kmeans"),
    )
    assert res.colourings == ("composition_kmeans", "edge_decaying")
    cfa = load_cfa(res.outdir / "cfa")
    assert any(row["namespace"] == "edge_decaying" for row in (cfa.colors or []))
    manifest = read_yaml(res.outdir / "manifest.yaml")
    assert manifest["edge_decaying"] == {"decay": 0.5, "iterations": 4, "mode": "average", "threshold": 0.5}


def test_colour_edges_by_decaying_averaging_rejects_decaying_source_and_validates(tmp_path: Path) -> None:
    """``edge_decaying`` rejects ``decaying`` as source, validates params, respects direction, and updates identity (#202)."""
    from metametro.bench.colourings import BuildContext, applicable
    from metametro.bench.materialize import materialize
    from metametro.contracts.colouring import paint_namespace
    from metametro.contracts.edge_colouring import colour_edges_by_decaying_averaging
    from metametro.errors import ContractError
    from metametro.formats.cfa.model import CfaGraph
    from metametro.formats.cfa.validator import parse_color_set

    base = CfaGraph(
        metadata={"schema_version": "1.0", "graph_id": "ed_check", "graph_type": "generic"},
        sequences={"n1": "AAAA", "n2": "CCCC", "n3": "GGGG"},
        nodes=[{"node_id": "n1"}, {"node_id": "n2"}, {"node_id": "n3"}],
        edges=[
            {"edge_id": "e1", "source": "n1", "target": "n2"},
            {"edge_id": "e2", "source": "n2", "target": "n3"},
        ],
        node_header=["node_id"],
        edge_header=["edge_id", "source", "target"],
    )
    # Graph carrying only a decaying layer is rejected (no double decaying).
    only_dec = paint_namespace(base, {"n1": [], "n2": [], "n3": ["c0"]}, {"e1": [], "e2": []}, namespace="decaying")
    with pytest.raises(ContractError):
        colour_edges_by_decaying_averaging(only_dec)
    with pytest.raises(ContractError):
        colour_edges_by_decaying_averaging(only_dec, source="decaying")
    assert not applicable(only_dec, BuildContext(selected=("edge_decaying",)))[0].available(only_dec, BuildContext(selected=("edge_decaying",)))

    # Directionality: label at n1 does not leak forward to e2 (n2 -> n3).
    fwd = paint_namespace(base, {"n1": ["c0"], "n2": [], "n3": []}, {"e1": [], "e2": []}, namespace="composition")
    out_fwd = colour_edges_by_decaying_averaging(fwd, decay=0.5, iterations=4, mode="average", threshold=0.5)
    iv = {int(r["color_id"]): r["value"] for r in (out_fwd.colors or []) if r["namespace"] == "edge_decaying"}
    ebins = {
        e["edge_id"]: [iv[c] for c in parse_color_set(e.get("color_set", "")) if c in iv]
        for e in out_fwd.edges
    }
    assert ebins == {"e1": ["composition:c0"], "e2": []}

    # Parameter validation.
    with pytest.raises(ContractError):
        colour_edges_by_decaying_averaging(fwd, decay=-0.1)
    with pytest.raises(ContractError):
        colour_edges_by_decaying_averaging(fwd, decay=True)  # type: ignore[arg-type]
    with pytest.raises(ContractError):
        colour_edges_by_decaying_averaging(fwd, iterations=0)
    with pytest.raises(ContractError):
        colour_edges_by_decaying_averaging(fwd, mode="bogus")
    with pytest.raises(ContractError):
        colour_edges_by_decaying_averaging(fwd, threshold=0.0)

    # Non-default decay/iterations alter build identity.
    r_def = materialize(
        fwd,
        tmp_path / "m_def",
        BuildContext(selected=("as_built", "edge_decaying")),
    )
    r_dec = materialize(
        fwd,
        tmp_path / "m_dec",
        BuildContext(selected=("as_built", "edge_decaying"), decay=0.9, decay_iterations=2),
    )
    assert r_def.identity != r_dec.identity


def test_metax_parsers_support_v2_gz_v1_and_samovar_tsv(tmp_path: Path) -> None:
    import gzip
    from metametro.contracts.classifiers import parse_metax_hits, parse_metax_output

    # Metax v2 gzipped classify.txt.gz with multi-taxon shares and taxid 0.
    v2_gz = tmp_path / "sample.classify.txt.gz"
    v2_text = (
        "#metax_classify\tversion=2.1.4\tdatabase_fingerprint=abc\tsequencer=Illumina\tpaired=false\n"
        "#read_id\ttaxid\trank\ttaxids\tshares\n"
        "a\t562\tspecies\t562;4932\t0.75000;0.25000\n"
        "b\t0\tno rank\t0\t1\n"
        "c\t9606\tspecies\t9606\t1\n"
    )
    v2_gz.write_bytes(gzip.compress(v2_text.encode("utf-8")))
    hits = parse_metax_hits(v2_gz)
    assert hits["a"] == {562: pytest.approx(0.75), 4932: pytest.approx(0.25)}
    assert hits["b"] == {}
    assert hits["c"] == {9606: pytest.approx(1.0)}
    assert parse_metax_output(v2_gz) == {"a": [562, 4932], "b": [], "c": [9606]}

    # Header-only Metax v2 file (no reads classified) yields empty dict.
    header_only = tmp_path / "empty_hits.classify.txt"
    header_only.write_text("#metax_classify\tversion=2.1.4\n#read_id\ttaxid\trank\ttaxids\tshares\n", encoding="utf-8")
    assert parse_metax_hits(header_only) == {}

    # SamovaR 2-column seq_id\ttaxid table with header and taxid 0.
    samovar_tsv = tmp_path / "samovar_metax.tsv"
    samovar_tsv.write_text("seq\ttaxID\na\t562\nb\t0\na\t4932\n", encoding="utf-8")
    assert parse_metax_output(samovar_tsv) == {"a": [562, 4932], "b": []}

    # Early Metax v0.80 format: read_name\ttaxon_name\ttaxid\trank\t...
    v080 = tmp_path / "v080.classify.txt"
    v080.write_text("a\tEscherichia coli\t562\tspecies\tEscherichia coli\nb\tunclassified\t0\tno rank\t\n", encoding="utf-8")
    assert parse_metax_output(v080) == {"a": [562], "b": []}


def test_metax_parser_rejects_malformed_inputs(tmp_path: Path) -> None:
    from metametro.contracts.classifiers import parse_metax_hits

    empty = tmp_path / "empty.txt"
    empty.write_text("   \n", encoding="utf-8")
    with pytest.raises(ContractError, match="empty Metax"):
        parse_metax_hits(empty)

    short = tmp_path / "short.txt"
    short.write_text("only_one_col\n", encoding="utf-8")
    with pytest.raises(ContractError, match="fewer than 2 columns"):
        parse_metax_hits(short)

    mismatch = tmp_path / "mismatch.txt"
    mismatch.write_text("a\t562\tspecies\t562;4932\t1.0\n", encoding="utf-8")
    with pytest.raises(ContractError, match="mismatched taxids and shares"):
        parse_metax_hits(mismatch)

    neg_share = tmp_path / "neg.txt"
    neg_share.write_text("a\t562\tspecies\t562\t-0.5\n", encoding="utf-8")
    with pytest.raises(ContractError, match="non-finite or negative share"):
        parse_metax_hits(neg_share)

    bad_tax = tmp_path / "bad_tax.txt"
    bad_tax.write_text("a\tnot_a_number\talso_bad\n", encoding="utf-8")
    with pytest.raises(ContractError, match="invalid taxid"):
        parse_metax_hits(bad_tax)


def test_metax_colouring_weighted_unweighted_and_cgt_roundtrip(tmp_path: Path) -> None:
    from metametro.contracts.classifiers import colour_from_metax_file, colour_from_metax_file_weighted
    from metametro.converters import cdbg_to_cgt, cfa_to_cdbg

    metax_out = tmp_path / "nodes.classify.txt"
    metax_out.write_text(
        "#metax_classify\tversion=2.1.4\n"
        "#read_id\ttaxid\trank\ttaxids\tshares\n"
        "a\t562\tspecies\t562;4932\t0.80000;0.20000\n"
        "b\t562\tspecies\t562\t0.50000\n",
        encoding="utf-8",
    )
    plain = colour_from_metax_file(_tiny(), metax_out, operation="replace")
    assert {r["namespace"] for r in plain.colors or []} == {"metax"}
    assert {r["value"] for r in plain.colors or []} == {"562", "4932"}
    assert plain.color_weights is None

    weighted = colour_from_metax_file_weighted(_tiny(), metax_out, operation="replace")
    color_of = {r["value"]: r["color_id"] for r in weighted.colors or [] if r["namespace"] == "metax"}
    weights = {
        (w["target_type"], w["target_id"], w["color_id"]): float(w["weight"])
        for w in weighted.color_weights or []
    }
    assert weights[("node", "a", color_of["562"])] == pytest.approx(0.8)
    assert weights[("node", "a", color_of["4932"])] == pytest.approx(0.2)
    assert weights[("node", "b", color_of["562"])] == pytest.approx(0.5)
    assert weights[("edge", "e", color_of["562"])] == pytest.approx(0.5)
    assert ("edge", "e", color_of["4932"]) not in weights

    # Downstream pipeline compatibility: CFA -> cDBG -> CGT and decaying.
    cdbg = cfa_to_cdbg(weighted)
    cgt = cdbg_to_cgt(cdbg)
    assert cgt.num_nodes == len(cdbg.unitigs)
    assert cgt.node_colors.shape[1] == 2
    assert cgt.node_color_weights is not None
    decayed = colour_decaying(plain, decay=0.5, iterations=2, threshold=0.2)
    assert any(r["namespace"] == "decaying" for r in decayed.colors or [])


def test_build_and_cli_with_metax_output(tmp_path: Path) -> None:
    from metametro.bench.cli import main as benchbuild_main
    from metametro.tables import read_yaml

    probe = build("bubble_strain_2", outdir=tmp_path / "probe")
    cfa = load_cfa(probe.outdir / "cfa")
    node_ids = [row["node_id"] for row in cfa.nodes]
    metax_file = tmp_path / "contigs.metax.classify.txt"
    lines = ["#metax_classify\tversion=2.1.4", "#read_id\ttaxid\trank\ttaxids\tshares"]
    for idx, nid in enumerate(node_ids):
        tid = 562 if idx % 2 == 0 else 4932
        lines.append(f"{nid}\t{tid}\tspecies\t{tid}\t1")
    metax_file.write_text("\n".join(lines) + "\n", encoding="utf-8")

    outdir = tmp_path / "bench_metax"
    rc = benchbuild_main(["bubble_strain_2", "--outdir", str(outdir), "--metax-output", str(metax_file)])
    assert rc == 0
    manifest = read_yaml(outdir / "manifest.yaml")
    assert "metax" in manifest["colourings"]
    loaded_cfa = load_cfa(outdir / "cfa")
    assert "metax" in {row["namespace"] for row in loaded_cfa.colors or []}
    loaded_cdbg = load_bench_cdbg(outdir, namespaces=namespaces_for(("metax",)))
    assert {row["namespace"] for row in loaded_cdbg.colors or []} == {"metax"}
    assert {row["value"] for row in loaded_cdbg.colors or []} == {"562", "4932"}


def test_run_metax_validation_and_subprocess(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    import gzip
    import subprocess as sp
    from metametro.contracts.classifiers import parse_metax_output, run_metax

    fasta = tmp_path / "nodes.fna"
    fasta.write_text(">a\nACGT\n", encoding="utf-8")
    db = tmp_path / "metax_db"
    db.mkdir()
    (db / "metax_db.mxi").write_bytes(b"idx")
    dmp = db / "taxdmp"
    dmp.mkdir()
    (dmp / "nodes.dmp").write_text("1\t|\t1\t|\tno rank\t|\n", encoding="utf-8")

    monkeypatch.setattr("metametro.contracts.classifiers.shutil.which", lambda _name: None)
    with pytest.raises(ContractError, match="metax is not on PATH"):
        run_metax(fasta, db, tmp_path / "out")

    monkeypatch.setattr("metametro.contracts.classifiers.shutil.which", lambda _name: "/usr/bin/metax")
    with pytest.raises(ContractError, match="missing index files"):
        run_metax(fasta, tmp_path / "no_db", tmp_path / "out")
    with pytest.raises(ContractError, match="missing nodes.dmp"):
        run_metax(fasta, db, tmp_path / "out", dmp_dir=tmp_path / "no_dmp")

    seen_cmd: list[str] = []

    def fake_run(cmd, **_kwargs):
        seen_cmd[:] = list(cmd)
        prefix = cmd[cmd.index("-o") + 1]
        out_gz = Path(f"{prefix}.classify.txt.gz")
        out_gz.write_bytes(gzip.compress(b"#metax_classify\tversion=2.1.4\n#read_id\ttaxid\trank\ttaxids\tshares\na\t562\tspecies\t562\t1\n"))
        return sp.CompletedProcess(cmd, 0, stdout="", stderr="")

    monkeypatch.setattr("metametro.contracts.classifiers.subprocess.run", fake_run)
    result = run_metax(fasta, db, tmp_path / "out.classify.txt.gz")
    assert result == tmp_path / "out.classify.txt.gz"
    assert "--save-classification" in seen_cmd
    assert "--dmp-dir" in seen_cmd and str(dmp) in seen_cmd


    # Metax 0.9.x (SAMOVAR layout): metax_db.json -> --db / --in-seq / --outprefix -> .classify.txt
    db09 = tmp_path / "metax_db_09"
    db09.mkdir()
    db09_json = db09 / "metax_db.json"
    db09_json.write_text("{}\n", encoding="utf-8")

    seen_09: list[list[str]] = []

    def fake_run_09(cmd, check=False, capture_output=True, text=True):
        seen_09.append(list(cmd))
        prefix = cmd[cmd.index("--outprefix") + 1]
        Path(f"{prefix}.classify.txt").write_text("read_id\ttaxid\na\t562\n", encoding="utf-8")
        return sp.CompletedProcess(cmd, 0, stdout="", stderr="")

    monkeypatch.setattr("metametro.contracts.classifiers.subprocess.run", fake_run_09)
    out09 = run_metax(fasta, db09, tmp_path / "out09.classify.txt", dmp_dir=dmp, threads=1)
    assert out09.is_file()
    assert parse_metax_output(out09) == {"a": [562]}
    assert "--db" in seen_09[-1] and str(db09_json) in seen_09[-1]
    assert "--in-seq" in seen_09[-1]
