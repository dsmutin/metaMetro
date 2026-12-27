"""Load a benchbuild ToCUMG and keep the colour namespaces a tool asked for.

Downstream packages do not invent colourings. They name the MetaMetro
namespaces they consume.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
from typing import Sequence

from metametro.bench.colourings import colouring_namespace
from metametro.bench.features import DEFAULT_K, node_feature_layer
from metametro.bench.spec import LibrarySpec
from metametro.contracts.colour_filter import filter_colours
from metametro.contracts.colouring import GOLD_NAMESPACES
from metametro.converters.cdbg_to_cgt import cdbg_to_cgt
from metametro.errors import ContractError
from metametro.formats.cdbg.io import load_cdbg
from metametro.formats.cdbg.model import Cdbg
from metametro.formats.cfa.io import load_cfa
from metametro.formats.cfa.model import CfaGraph
from metametro.formats.cgt.model import Cgt
from metametro.tables import read_yaml


def namespaces_for(colourings: Sequence[str]) -> list[str]:
    """Map colouring names to colour-dictionary namespaces.

    ``as_built`` has no single namespace and is skipped here. Select those
    colours by naming the namespaces that the builder already wrote
    (``sample``, ``composition``, ...). A bench's gold namespaces (``taxon``;
    ``transport_type`` and ``route`` on spb) are not colour namespaces of a
    built graph; read them with ``load_bench_gold``.
    """
    found: list[str] = []
    missing: list[str] = []
    for name in colourings:
        namespace = colouring_namespace(name)
        if namespace is None:
            if name != "as_built":
                missing.append(str(name))
            continue
        if namespace not in found:
            found.append(namespace)
    if missing:
        raise ContractError([f"unknown colouring: {', '.join(missing)}"])
    return found


def bench_gold_namespaces(outdir: Path) -> frozenset[str]:
    """Gold namespaces declared in ``manifest.yaml``, plus ``GOLD_NAMESPACES``.

    A directory without a manifest gives ``GOLD_NAMESPACES``. A manifest written
    before benches declared their gold (no ``gold_namespaces``) raises
    ``ContractError``: its graphs may still carry gold such as ``genome``,
    ``route`` or ``type`` as colours, so the bench must be rebuilt.
    """
    path = Path(outdir) / "manifest.yaml"
    if not path.is_file():
        return GOLD_NAMESPACES
    manifest = read_yaml(path) or {}
    if "gold_namespaces" not in manifest:
        raise ContractError(
            [
                f"{path} has no gold_namespaces: the bench was built before MetaMetro 0.23.0 and its graphs "
                "may carry gold labels as colours; rebuild the bench"
            ]
        )
    return GOLD_NAMESPACES | frozenset(str(name) for name in manifest["gold_namespaces"] or [])


def bench_libraries(outdir: str | Path) -> tuple[LibrarySpec, ...]:
    """Return sequencing libraries declared in ``manifest.yaml`` (#1361).

    Legacy benches without ``manifest.yaml`` or without a ``libraries`` key
    return an empty tuple rather than failing.
    """
    path = Path(outdir) / "manifest.yaml"
    if not path.is_file():
        return ()
    manifest = read_yaml(path) or {}
    raw = manifest.get("libraries")
    if raw is None:
        return ()
    if not isinstance(raw, list):
        raise ContractError([f"{path} libraries must be a list"])
    libs: list[LibrarySpec] = []
    seen: set[str] = set()
    for item in raw:
        spec = LibrarySpec.from_manifest_dict(item)
        if spec.library_id in seen:
            raise ContractError([f"{path} has duplicate library_id: {spec.library_id!r}"])
        seen.add(spec.library_id)
        libs.append(spec)
    return tuple(libs)


def _reject_gold(outdir: Path, namespaces: Sequence[str] | None) -> frozenset[str]:
    """Fail loudly instead of returning an uncoloured graph for a gold namespace."""
    declared = bench_gold_namespaces(outdir)
    gold = sorted({str(name) for name in namespaces or []} & declared)
    if gold:
        raise ContractError(
            [f"{name} is gold ground truth, not a colour namespace; read it with load_bench_gold" for name in gold]
        )
    return declared


def load_bench_cfa(outdir: Path, *, namespaces: Sequence[str] | None = None) -> CfaGraph:
    """Load the CFA from a ``benchbuild`` directory and optionally filter colours."""
    declared = _reject_gold(outdir, namespaces)
    graph = load_cfa(Path(outdir) / "cfa")
    if namespaces:
        graph = filter_colours(graph, namespaces=namespaces, gold_namespaces=declared)
    return graph


def load_bench_cdbg(outdir: Path, *, namespaces: Sequence[str] | None = None) -> Cdbg:
    """Load the CDBG (ToCUMG) and keep the named colour namespaces."""
    declared = _reject_gold(outdir, namespaces)
    graph = load_cdbg(Path(outdir) / "cdbg")
    if namespaces:
        graph = filter_colours(graph, namespaces=namespaces, gold_namespaces=declared)
    return graph


def load_bench_cgt(
    outdir: Path,
    *,
    namespaces: Sequence[str] | None = None,
    features: bool = True,
) -> Cgt:
    """Load a CGT. Namespace selection is applied on the CDBG, then retensorised.

    A stored CGT has no colour dictionary, so a namespace filter cannot be
    applied to the ``.npy`` masks directly. ``features=True`` rebuilds the
    feature layer (k-mer composition and coverage) in ``node_features`` with the
    ``k`` recorded in ``manifest.yaml``. ``features=False`` gives an empty
    ``node_features`` as before. Colours do not depend on this flag.
    """
    cdbg = load_bench_cdbg(outdir, namespaces=namespaces)
    if not features:
        return cdbg_to_cgt(cdbg, node_feature_names=[], edge_feature_names=[])
    manifest_path = Path(outdir) / "manifest.yaml"
    manifest = read_yaml(manifest_path) if manifest_path.is_file() else {}
    k = int((manifest.get("features") or {}).get("kmer_k", DEFAULT_K))
    node_features, node_names = node_feature_layer(cdbg, load_cfa(Path(outdir) / "cfa"), k=k)
    return cdbg_to_cgt(
        cdbg,
        node_features=node_features if node_names else None,
        node_feature_names=node_names,
        edge_feature_names=[],
    )


def load_bench_states(outdir: Path, *, node_namespace: str, edge_namespaces: tuple[str, ...]):
    """``build_geometric_states`` on a bench CFA, with targets read from its gold.

    The node classes (``node_labels``, ``node_class_names``) and edge targets of
    a gold namespace come from ``ground_truth/``; the returned CDBG and CGT carry
    only the bench's colours. Requires longitude and latitude columns (spb, roxel).
    """
    from metametro.bench.ground_truth import load_bench_gold_all
    from metametro.states import build_geometric_states

    return build_geometric_states(
        load_cfa(Path(outdir) / "cfa"),
        node_namespace=node_namespace,
        edge_namespaces=tuple(edge_namespaces),
        gold=load_bench_gold_all(outdir),
    )


def load_bench_cgt_with_labels(
    outdir: Path,
    *,
    gold_namespace: str | None = None,
    namespaces: Sequence[str] | None = None,
    features: bool = True,
) -> Cgt:
    """Load a bench CGT with ``node_labels`` joined in memory from ``ground_truth/`` (#282).

    Graph files under ``cfa/``, ``cdbg/``, and ``cgt/`` are never modified and
    stay free of gold labels. ``node_labels`` is an ``int64`` vector aligned
    with the dense CGT nodes; ``metadata["node_class_names"]`` records the
    corresponding class labels (singletons in ``GoldLabels.values`` order, then
    sorted multi-label combinations joined with ``","``, then ``"unlabelled"``
    when any unitig has no gold label). When ``gold_namespace`` is omitted, the
    sole gold namespace present under ``ground_truth/`` is selected.
    """
    from metametro.bench.ground_truth import load_bench_gold, load_bench_gold_all, load_bench_gold_cgt

    root = Path(outdir)
    if gold_namespace is None:
        available = load_bench_gold_all(root)
        if not available:
            raise ContractError([f"no gold labels under {root / 'ground_truth'}"])
        if len(available) > 1:
            names = ", ".join(sorted(available))
            raise ContractError([f"multiple gold namespaces ({names}); pass gold_namespace explicitly"])
        selected = next(iter(available))
        gold = available[selected]
    else:
        selected = gold_namespace
        gold = load_bench_gold(root, selected)

    cgt = load_bench_cgt(root, namespaces=namespaces, features=features)
    gold_cgt = load_bench_gold_cgt(root, namespace=selected)
    if gold_cgt.num_nodes != cgt.num_nodes:
        raise ContractError(["gold CGT node count does not match bench CGT"])

    raw_labels: list[str] = []
    composites: set[str] = set()
    has_unlabelled = False
    for idx in range(cgt.num_nodes):
        active = [gold.values[col] for col in range(len(gold.values)) if gold_cgt.node_colors[idx, col]]
        if not active:
            raw_labels.append("unlabelled")
            has_unlabelled = True
        elif len(active) == 1:
            raw_labels.append(active[0])
        else:
            joined = ",".join(active)
            raw_labels.append(joined)
            composites.add(joined)

    observed = set(raw_labels)
    class_names = [value for value in gold.values if value in observed]
    class_names.extend(sorted(composites))
    if has_unlabelled:
        class_names.append("unlabelled")

    index_of = {name: idx for idx, name in enumerate(class_names)}
    cgt.node_labels = np.array([index_of[label] for label in raw_labels], dtype=np.int64)
    cgt.metadata["node_class_names"] = class_names
    cgt.metadata["gold_label_namespace"] = selected
    return cgt
