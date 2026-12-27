"""Colourings plugged into MetaMetro.

``benchbuild`` applies every auto colouring registered here that can run on
the build. A benchmark does not freeze that list, so a colouring added after
the benchmark was written is applied on the next build. Colourings with
``auto=False`` run only when ``--colouring`` names them.

Namespaces:

- ``as_built`` keeps colours already on the graph (transit, roxel, samples).
  Gold ``taxon`` colours are not kept: ``materialize`` moves them to
  ``ground_truth/`` before any colouring runs (see ``metametro.bench.ground_truth``).
- ``read_depth`` → ``sample``
- ``composition_kmeans`` → ``composition`` (k-means of the CGT node features)
- ``kraken2`` → ``kraken2``
- ``kaiju`` → ``kaiju``
- ``metax`` → ``metax``
- ``decaying`` → ``decaying`` (leaks the first of ``sample``, ``kraken2``,
  ``kaiju``, ``metax``, ``composition`` on the graph; never gold)
- ``read_accession`` → ``accession`` (explicit only; simulated accessions leak truth)
"""

from __future__ import annotations

from metametro.contracts.colouring import ColouringPolicy, namespace_policy

from dataclasses import dataclass
from pathlib import Path
from typing import Callable

from metametro.contracts.classifiers import (
    colour_from_kaiju_file,
    colour_from_kraken2_file,
    colour_from_metax_file,
    metax_db_ready,
    run_kaiju,
    run_kraken2,
    run_metax,
    write_node_fasta,
)
from metametro.bench.features import node_feature_matrix
from metametro.contracts.colouring import colour_by_read_accessions, colour_by_reads, paint_namespace
from metametro.contracts.composition import kmeans_labels
from metametro.contracts.decaying import colour_decaying, decay_sources
from metametro.contracts.cross_assembly import colour_by_evidence_assembly
from metametro.contracts.functional import colour_by_functional_annotation, diamond_available
from metametro.formats.cfa.model import CfaGraph


@dataclass
class BuildContext:
    """Inputs a colouring may use. Missing inputs make that colouring unavailable."""

    reads: list[tuple[str, str, str]] | None = None
    samples: list[str] | None = None
    min_vertex_depth: int = 1
    min_edge_kmer_density: int = 2
    selected: tuple[str, ...] | None = None
    work_dir: Path | None = None
    kraken_db: Path | None = None
    kaiju_db: Path | None = None
    metax_db: Path | None = None
    metax_dmp_dir: Path | None = None
    kraken_output: Path | None = None
    kaiju_output: Path | None = None
    metax_output: Path | None = None
    composition_k: int = 4
    composition_n_clusters: int = 8
    composition_seed: int = 0
    decay: float = 0.5
    decay_iterations: int = 4
    decay_threshold: float = 0.5
    edge_colouring_mode: str = "average"
    edge_colouring_threshold: float = 0.5
    diamond_db: Path | None = None
    functional_hits_tsv: Path | None = None
    diamond_max_evalue: float = 1e-5
    diamond_min_pident: float = 30.0
    evidence_fasta: Path | None = None
    evidence_paf: Path | None = None
    evidence_backend: str = "minimap2"
    evidence_params: dict[str, object] | None = None


@dataclass(frozen=True)
class Colouring:
    """One registered colouring."""

    name: str
    apply: Callable[[CfaGraph, BuildContext], CfaGraph]
    available: Callable[[CfaGraph, BuildContext], bool]
    auto: bool = True
    namespace: str | None = None
    policy: ColouringPolicy | None = None


_REGISTRY: dict[str, Colouring] = {}

NAMESPACES = {
    "as_built": None,
    "read_depth": "sample",
    "composition_kmeans": "composition",
    "kraken2": "kraken2",
    "kaiju": "kaiju",
    "metax": "metax",
    "functional": "functional",
    "evidence_assembly": "evidence_support",
    "decaying": "decaying",
    "read_accession": "accession",
    "coverage": "coverage",
    "entropy": "entropy",
    "edge_average": "edge_average",
    "edge_decaying": "edge_decaying",
}


def register(
    name: str,
    apply: Callable[[CfaGraph, BuildContext], CfaGraph],
    *,
    available: Callable[[CfaGraph, BuildContext], bool] | None = None,
    auto: bool = True,
    namespace: str | None = None,
    policy: ColouringPolicy | None = None,
) -> None:
    """Register ``name``. Registering the same name again replaces the colouring."""
    if not name or any(char.isspace() for char in name):
        raise ValueError(f"colouring name must be a non-empty token, got {name!r}")
    ready = available if available is not None else (lambda _graph, _ctx: True)
    resolved_policy = policy if policy is not None else (namespace_policy(namespace) if namespace is not None else None)
    _REGISTRY[name] = Colouring(name=name, apply=apply, available=ready, auto=auto, namespace=namespace, policy=resolved_policy)


def unregister(name: str) -> None:
    """Remove a colouring. Used by tests that install a temporary colouring."""
    _REGISTRY.pop(name, None)


def registered_names() -> tuple[str, ...]:
    """Return colouring names in registration order."""
    return tuple(_REGISTRY)


def listed_colourings() -> tuple[tuple[str, str | None, bool], ...]:
    """Return ``(name, namespace, auto)`` for every registered colouring."""
    return tuple((item.name, item.namespace, item.auto) for item in _REGISTRY.values())


def colouring_namespace(name: str) -> str | None:
    """Return the colour dictionary namespace written by ``name``, if it is one namespace."""
    if name in _REGISTRY:
        return _REGISTRY[name].namespace
    return NAMESPACES.get(name)


def applicable(graph: CfaGraph, ctx: BuildContext) -> tuple[Colouring, ...]:
    """Return colourings to run, honouring an explicit selection.

    Without a selection, every automatic colouring is returned in registration
    order. The caller checks availability on the graph as coloured so far and
    skips one that cannot run, so ``decaying`` sees the layers written before
    it. With a selection, every selected colouring is returned in order and the
    caller must fail rather than skip one that cannot run. ``graph`` is kept
    for callers that pass it; it no longer filters the list.
    """
    if ctx.selected is None:
        chosen = {name: item for name, item in _REGISTRY.items() if item.auto}
        missing: list[str] = []
    else:
        selected_set = set(ctx.selected)
        chosen = {name: item for name, item in _REGISTRY.items() if name in selected_set}
        missing = [name for name in ctx.selected if name not in _REGISTRY]
    if missing:
        from metametro.errors import ContractError

        raise ContractError([f"unknown colouring: {', '.join(missing)}"])
    return tuple(chosen.values())


def _as_built(graph: CfaGraph, _ctx: BuildContext) -> CfaGraph:
    return graph


def _has_k(graph: CfaGraph) -> bool:
    k = graph.metadata.get("k")
    return isinstance(k, int) and not isinstance(k, bool) and k > 0


def _already_coloured(graph: CfaGraph) -> bool:
    for row in list(graph.nodes) + list(graph.edges):
        if str(row.get("color_set", "")).strip():
            return True
    return False


def _operation(graph: CfaGraph) -> str:
    return "merge" if _already_coloured(graph) else "replace"


def _reads_available(graph: CfaGraph, ctx: BuildContext) -> bool:
    return bool(ctx.reads) and bool(ctx.samples) and _has_k(graph)


def _read_depth(graph: CfaGraph, ctx: BuildContext) -> CfaGraph:
    assert ctx.reads is not None and ctx.samples is not None
    return colour_by_reads(
        graph,
        ctx.reads,
        ctx.samples,
        min_vertex_depth=ctx.min_vertex_depth,
        min_edge_kmer_density=ctx.min_edge_kmer_density,
        operation=_operation(graph),
        namespace="sample",
    )


def _composition_available(graph: CfaGraph, ctx: BuildContext) -> bool:
    if len(graph.nodes) < 2 or not all(graph.sequences.get(row["node_id"], "") for row in graph.nodes):
        return False
    unitigs, _matrix = node_feature_matrix(graph, k=ctx.composition_k)
    return len(unitigs) >= 2


def _composition(graph: CfaGraph, ctx: BuildContext) -> CfaGraph:
    """Cluster the CGT node features (k-mer columns and coverage) of each unitig.

    This is ``kmeans_onehot(cgt.node_features, n_clusters, seed)``: label ``i``
    is ``cluster_i`` and colour ids follow label order, so the ``composition``
    columns of ``node_colors`` are that one-hot matrix. Every member node of a
    unitig gets the unitig's cluster; an edge keeps it when both ends share it.
    """
    unitigs, matrix = node_feature_matrix(graph, k=ctx.composition_k)
    labels = kmeans_labels(matrix, ctx.composition_n_clusters, ctx.composition_seed)
    by_node = {
        member: f"cluster_{int(label)}" for unitig, label in zip(unitigs, labels) for member in unitig.members
    }
    node_values = {row["node_id"]: [by_node[row["node_id"]]] for row in graph.nodes}
    edge_values: dict[str, list[str]] = {}
    for row in graph.edges:
        left = by_node[row["source"]]
        right = by_node[row["target"]]
        edge_values[row["edge_id"]] = [left] if left == right else []
    return paint_namespace(
        graph,
        node_values,
        edge_values,
        namespace="composition",
        operation=_operation(graph),
        values=[f"cluster_{index}" for index in range(int(labels.max()) + 1)],
    )


def _decaying_available(graph: CfaGraph, _ctx: BuildContext) -> bool:
    return bool(graph.edges) and bool(decay_sources(graph))


def _decaying(graph: CfaGraph, ctx: BuildContext) -> CfaGraph:
    return colour_decaying(
        graph,
        decay=ctx.decay,
        iterations=ctx.decay_iterations,
        threshold=ctx.decay_threshold,
        operation=_operation(graph),
    )


def _kraken_available(graph: CfaGraph, ctx: BuildContext) -> bool:
    if not graph.nodes:
        return False
    if ctx.kraken_output is not None and Path(ctx.kraken_output).is_file():
        return True
    db = ctx.kraken_db
    return db is not None and (Path(db) / "hash.k2d").is_file() and shutil_which("kraken2") is not None


def _kaiju_available(graph: CfaGraph, ctx: BuildContext) -> bool:
    if not graph.nodes:
        return False
    if ctx.kaiju_output is not None and Path(ctx.kaiju_output).is_file():
        return True
    db = ctx.kaiju_db
    if db is None:
        return False
    has_fmi = next(Path(db).glob("*.fmi"), None) is not None
    return has_fmi and shutil_which("kaiju") is not None


def _metax_available(graph: CfaGraph, ctx: BuildContext) -> bool:
    if not graph.nodes:
        return False
    if ctx.metax_output is not None and Path(ctx.metax_output).is_file():
        return True
    db = ctx.metax_db
    return db is not None and metax_db_ready(Path(db)) and shutil_which("metax") is not None


def shutil_which(name: str) -> str | None:
    """Wrap ``shutil.which`` so tests can patch this module."""
    import shutil

    return shutil.which(name)


def _work(ctx: BuildContext) -> Path:
    if ctx.work_dir is not None:
        return Path(ctx.work_dir)
    return Path("work")


def _kraken2(graph: CfaGraph, ctx: BuildContext) -> CfaGraph:
    if ctx.kraken_output is not None and Path(ctx.kraken_output).is_file():
        return colour_from_kraken2_file(graph, Path(ctx.kraken_output), operation=_operation(graph))
    assert ctx.kraken_db is not None
    fasta = write_node_fasta(graph, _work(ctx) / "classifier" / "nodes.fna")
    output = run_kraken2(fasta, Path(ctx.kraken_db), _work(ctx) / "classifier" / "contigs.kraken")
    return colour_from_kraken2_file(graph, output, operation=_operation(graph))


def _kaiju(graph: CfaGraph, ctx: BuildContext) -> CfaGraph:
    if ctx.kaiju_output is not None and Path(ctx.kaiju_output).is_file():
        return colour_from_kaiju_file(graph, Path(ctx.kaiju_output), operation=_operation(graph))
    assert ctx.kaiju_db is not None
    fasta = write_node_fasta(graph, _work(ctx) / "classifier" / "nodes.fna")
    output = run_kaiju(fasta, Path(ctx.kaiju_db), _work(ctx) / "classifier" / "contigs.kaiju")
    return colour_from_kaiju_file(graph, output, operation=_operation(graph))


def _metax(graph: CfaGraph, ctx: BuildContext) -> CfaGraph:
    if ctx.metax_output is not None and Path(ctx.metax_output).is_file():
        return colour_from_metax_file(graph, Path(ctx.metax_output), operation=_operation(graph))
    assert ctx.metax_db is not None
    fasta = write_node_fasta(graph, _work(ctx) / "classifier" / "nodes.fna")
    output = run_metax(
        fasta,
        Path(ctx.metax_db),
        _work(ctx) / "classifier" / "contigs.metax",
        dmp_dir=Path(ctx.metax_dmp_dir) if ctx.metax_dmp_dir is not None else None,
    )
    return colour_from_metax_file(graph, output, operation=_operation(graph))


def _accession(graph: CfaGraph, ctx: BuildContext) -> CfaGraph:
    assert ctx.reads is not None
    return colour_by_read_accessions(
        graph,
        ctx.reads,
        min_vertex_depth=ctx.min_vertex_depth,
        min_edge_kmer_density=ctx.min_edge_kmer_density,
        operation=_operation(graph),
    )


def _coverage_available(graph: CfaGraph, _ctx: BuildContext) -> bool:
    from metametro.contracts.coverage import has_node_coverage

    return has_node_coverage(graph)


def _coverage(graph: CfaGraph, _ctx: BuildContext) -> CfaGraph:
    from metametro.contracts.coverage import colour_by_coverage

    return colour_by_coverage(graph, operation=_operation(graph))


def _entropy_available(graph: CfaGraph, _ctx: BuildContext) -> bool:
    return bool(graph.nodes) and all(graph.sequences.get(row["node_id"], "") for row in graph.nodes)


def _entropy(graph: CfaGraph, _ctx: BuildContext) -> CfaGraph:
    from metametro.contracts.entropy import colour_by_entropy

    return colour_by_entropy(graph, operation=_operation(graph))


def _edge_average_available(graph: CfaGraph, _ctx: BuildContext) -> bool:
    from metametro.contracts.edge_colouring import edge_colour_sources

    return bool(graph.edges) and bool(edge_colour_sources(graph))


def _edge_decaying_available(graph: CfaGraph, _ctx: BuildContext) -> bool:
    from metametro.contracts.edge_colouring import edge_colour_sources

    return bool(graph.edges) and bool(edge_colour_sources(graph, exclude_namespaces=("decaying",)))


def _edge_average(graph: CfaGraph, ctx: BuildContext) -> CfaGraph:
    from metametro.contracts.edge_colouring import colour_edges_by_averaging

    return colour_edges_by_averaging(
        graph,
        mode=ctx.edge_colouring_mode,
        threshold=ctx.edge_colouring_threshold,
        operation=_operation(graph),
    )


def _edge_decaying(graph: CfaGraph, ctx: BuildContext) -> CfaGraph:
    from metametro.contracts.edge_colouring import colour_edges_by_decaying_averaging

    return colour_edges_by_decaying_averaging(
        graph,
        decay=ctx.decay,
        iterations=ctx.decay_iterations,
        mode=ctx.edge_colouring_mode,
        threshold=ctx.edge_colouring_threshold,
        operation=_operation(graph),
    )


def _functional_available(_graph: CfaGraph, ctx: BuildContext) -> bool:
    if ctx.functional_hits_tsv is not None and Path(ctx.functional_hits_tsv).exists():
        return True
    return (
        ctx.diamond_db is not None
        and Path(ctx.diamond_db).exists()
        and ctx.work_dir is not None
        and diamond_available()
    )


def _functional(graph: CfaGraph, ctx: BuildContext) -> CfaGraph:
    return colour_by_functional_annotation(
        graph,
        hits_tsv=ctx.functional_hits_tsv,
        diamond_db=ctx.diamond_db,
        work_dir=ctx.work_dir,
        max_evalue=ctx.diamond_max_evalue,
        min_pident=ctx.diamond_min_pident,
        namespace="functional",
    )


def _evidence_available(_graph: CfaGraph, ctx: BuildContext) -> bool:
    if ctx.evidence_paf is not None and Path(ctx.evidence_paf).exists():
        return True
    if ctx.evidence_fasta is None or not Path(ctx.evidence_fasta).exists():
        return False
    if ctx.evidence_backend == "kmer_containment":
        return True
    return ctx.work_dir is not None and shutil_which("minimap2") is not None


def _evidence_assembly(graph: CfaGraph, ctx: BuildContext) -> CfaGraph:
    if ctx.evidence_paf is not None:
        return colour_by_evidence_assembly(
            graph,
            backend="paf",
            params={"paf_path": str(ctx.evidence_paf), **(ctx.evidence_params or {})},
        )
    return colour_by_evidence_assembly(
        graph,
        ctx.evidence_fasta,
        backend=ctx.evidence_backend,
        params=ctx.evidence_params,
        work_dir=ctx.work_dir,
    )


def _install_builtins() -> None:
    if "as_built" not in _REGISTRY:
        register("as_built", _as_built, namespace=None)
    if "read_depth" not in _REGISTRY:
        register("read_depth", _read_depth, available=_reads_available, namespace="sample")
    if "composition_kmeans" not in _REGISTRY:
        register("composition_kmeans", _composition, available=_composition_available, namespace="composition")
    if "kraken2" not in _REGISTRY:
        register("kraken2", _kraken2, available=_kraken_available, namespace="kraken2")
    if "kaiju" not in _REGISTRY:
        register("kaiju", _kaiju, available=_kaiju_available, namespace="kaiju")
    if "metax" not in _REGISTRY:
        register("metax", _metax, available=_metax_available, namespace="metax")
    if "read_accession" not in _REGISTRY:
        register(
            "read_accession",
            _accession,
            available=_reads_available,
            auto=False,
            namespace="accession",
        )
    if "coverage" not in _REGISTRY:
        register("coverage", _coverage, available=_coverage_available, auto=False, namespace="coverage")
    if "entropy" not in _REGISTRY:
        register("entropy", _entropy, available=_entropy_available, auto=False, namespace="entropy")
    if "functional" not in _REGISTRY:
        register("functional", _functional, available=_functional_available, namespace="functional")
    if "evidence_assembly" not in _REGISTRY:
        register("evidence_assembly", _evidence_assembly, available=_evidence_available, namespace="evidence_support")
    if "decaying" not in _REGISTRY:
        register("decaying", _decaying, available=_decaying_available, namespace="decaying")
    if "edge_average" not in _REGISTRY:
        register("edge_average", _edge_average, available=_edge_average_available, auto=False, namespace="edge_average")
    if "edge_decaying" not in _REGISTRY:
        register("edge_decaying", _edge_decaying, available=_edge_decaying_available, auto=False, namespace="edge_decaying")


_install_builtins()
