"""Write CFA, CDBG, and CGT after every applicable colouring.

The CGT carries the feature layer from ``metametro.bench.features``. Gold
colours, columns, and labels (the bench's declared gold namespaces, ``taxon``
by default) are moved to ``ground_truth/`` before any colouring runs, so no
colouring and no graph file sees them.
"""

from __future__ import annotations

from collections.abc import Callable, Iterable
from dataclasses import dataclass
from pathlib import Path

from metametro.bench.colourings import BuildContext, applicable
from metametro.bench.features import node_feature_layer
from metametro.bench.ground_truth import gold_identity_lines, split_gold, write_gold, write_gold_digest
import metametro
from metametro.bench.identity import graph_identity, metametro_commit, write_identity
from metametro.bench.leakage import assert_cgt_no_target_leak, assert_no_target_leak
from metametro.contracts.colouring import GOLD_NAMESPACES
from metametro.converters.cdbg_to_cgt import cdbg_to_cgt
from metametro.converters.cfa_to_cdbg import cfa_to_cdbg
from metametro.formats.cdbg.io import dump_cdbg
from metametro.formats.cfa.io import dump_cfa
from metametro.formats.cgt.io import dump_cgt
from metametro.identity import assert_cgt_matches_cdbg
from metametro.formats.cfa.model import CfaGraph
from metametro.tables import write_yaml


@dataclass(frozen=True)
class Materialized:
    """Paths and the identity of one coloured build."""

    outdir: Path
    colourings: tuple[str, ...]
    identity: str
    n_nodes: int
    n_edges: int
    n_unitigs: int


def materialize(
    graph: CfaGraph,
    outdir: Path,
    ctx: BuildContext,
    *,
    gold_namespaces: Iterable[str] = GOLD_NAMESPACES,
    before_identity: Callable[[Path], object] | None = None,
) -> Materialized:
    """Apply colourings, reject target leakage, and write the three graphs.

    ``gold_namespaces`` is the bench's declared gold set; it is written to
    ``manifest.yaml`` so loaders refuse those namespaces as colours.
    ``before_identity(outdir)`` runs after the graphs and gold are written and
    before ``identity.sha256`` and ``manifest.yaml``, so a step that fails there
    leaves no folder that looks built. ``gold.sha256`` (every file under
    ``ground_truth/``) is written next, and its digest goes to ``manifest.yaml``
    as ``gold_sha256``; neither is part of ``identity.sha256``.
    """
    declared = tuple(dict.fromkeys(str(name) for name in gold_namespaces))
    graph, gold = split_gold(graph, declared)
    coloured = graph
    names: list[str] = []
    for colouring in applicable(graph, ctx):
        if not colouring.available(coloured, ctx):
            if ctx.selected is None:
                continue
            from metametro.errors import ContractError

            raise ContractError([f"selected colouring cannot run on this graph: {colouring.name}"])
        coloured = colouring.apply(coloured, ctx)
        names.append(colouring.name)
    if not names:
        from metametro.errors import ContractError

        raise ContractError(["no colouring could be applied"])
    assert_no_target_leak(coloured, gold_namespaces=declared)
    outdir.mkdir(parents=True, exist_ok=True)
    write_gold(outdir, gold, coloured)
    dump_cfa(coloured, outdir / "cfa")
    cdbg = cfa_to_cdbg(coloured)
    dump_cdbg(cdbg, outdir / "cdbg")
    node_features, node_names = node_feature_layer(cdbg, coloured, k=ctx.composition_k)
    cgt = cdbg_to_cgt(
        cdbg,
        node_features=node_features if node_names else None,
        node_feature_names=node_names,
        edge_feature_names=[],
    )
    assert_cgt_no_target_leak(cgt)
    assert_cgt_matches_cdbg(cgt, cdbg)
    dump_cgt(cgt, outdir / "cgt")
    if before_identity is not None:
        before_identity(outdir)
    gold_sha256 = write_gold_digest(outdir)
    applied = tuple(names)
    extra_identity: list[str] = []
    if ctx.composition_k != 4:
        extra_identity.append(f"features\tkmer_k={ctx.composition_k}")
    if ctx.composition_n_clusters != 8:
        extra_identity.append(f"composition\tn_clusters={ctx.composition_n_clusters}")
    if "edge_average" in applied:
        if ctx.edge_colouring_mode != "average":
            extra_identity.append(f"edge_average\tmode={ctx.edge_colouring_mode}")
        if ctx.edge_colouring_threshold != 0.5:
            extra_identity.append(f"edge_average\tthreshold={ctx.edge_colouring_threshold}")
    if "edge_decaying" in applied:
        if ctx.decay != 0.5:
            extra_identity.append(f"edge_decaying\tdecay={ctx.decay}")
        if ctx.decay_iterations != 4:
            extra_identity.append(f"edge_decaying\titerations={ctx.decay_iterations}")
        if ctx.edge_colouring_mode != "average":
            extra_identity.append(f"edge_decaying\tmode={ctx.edge_colouring_mode}")
        if ctx.edge_colouring_threshold != 0.5:
            extra_identity.append(f"edge_decaying\tthreshold={ctx.edge_colouring_threshold}")
    digest = graph_identity(
        coloured, colourings=applied, ground_truth=gold_identity_lines(gold), extra=extra_identity
    )
    write_identity(outdir / "identity.sha256", digest)
    write_yaml(
        outdir / "manifest.yaml",
        {
            "status": "built",
            "colourings": list(applied),
            "colourings_requested": None if ctx.selected is None else list(ctx.selected),
            "metametro_version": metametro.__version__,
            "metametro_commit": metametro_commit(),
            "structures": ["cfa", "cdbg", "cgt"],
            "identity": digest,
            "n_nodes": len(coloured.nodes),
            "n_edges": len(coloured.edges),
            "n_unitigs": len(cdbg.unitigs),
            "features": {"kmer_k": ctx.composition_k, "node": len(node_names)},
            "composition_n_clusters": ctx.composition_n_clusters,
            **({"edge_colouring": {"mode": ctx.edge_colouring_mode, "threshold": ctx.edge_colouring_threshold}} if "edge_average" in applied else {}),
            **({"edge_decaying": {"decay": ctx.decay, "iterations": ctx.decay_iterations, "mode": ctx.edge_colouring_mode, "threshold": ctx.edge_colouring_threshold}} if "edge_decaying" in applied else {}),
            "gold_namespaces": list(declared),
            "gold_sha256": gold_sha256,
        },
    )
    return Materialized(
        outdir=outdir,
        colourings=applied,
        identity=digest,
        n_nodes=len(coloured.nodes),
        n_edges=len(coloured.edges),
        n_unitigs=len(cdbg.unitigs),
    )
