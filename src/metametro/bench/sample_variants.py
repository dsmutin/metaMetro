"""Raw and enriched input variants of the synthetic in-process benchmarks (#1175).

* ``raw``: the graph carries only its generated ``coverage``; no ``sample`` layer.
* ``enriched``: a ``sample`` layer from synthetic reads. On ``synthetic_reads_2``
  and ``bubble_reads_2`` this is the ``read_depth`` colouring of their simulated
  reads. On the hand-built ``bubble_*`` graphs, conditional samples are simulated
  from the graph sequence: every simple path through the graph is a synthetic
  molecule, and each sample draws reads from its own subset of the molecules:
  the paths that take one branch at the first node where paths diverge (or
  even- or odd-numbered paths when no path diverges), so the branches of a
  bubble get different coverage in different samples. A node or edge gets a sample colour when at least one read of that
  sample contains its sequence (forward or reverse strand).

The reads are simulated from the graph sequences and topology only. Nothing is
read from ``ground_truth/`` or from gold colours.
"""

from __future__ import annotations

import random
from pathlib import Path

from metametro.bench.colourings import BuildContext
from metametro.contracts.colouring import paint_namespace
from metametro.errors import ContractError
from metametro.formats.cfa.model import CfaGraph

INPUT_VARIANTS = ("raw", "enriched")
READ_BENCHES = frozenset({"synthetic_reads_2", "bubble_reads_2"})
HAND_BUILT_BUBBLE_BENCHES = frozenset(
    {"bubble_strain_2", "bubble_error_1", "bubble_nested_2", "bubble_shared_2", "bubble_strain_3_n50"}
)
SYNTHETIC_BENCHES = READ_BENCHES | HAND_BUILT_BUBBLE_BENCHES

# sample_a reads the first branch at the first divergence, sample_b the other.
SAMPLE_PATH_PARITY = {"sample_a": 0, "sample_b": 1}
READS_PER_SAMPLE = 60
SEED = 1175
_COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def check_input_variant(bench: str, variant: str | None) -> None:
    """Raise ``ContractError`` for an unknown variant or a bench without variants."""
    if variant is None:
        return
    if variant not in INPUT_VARIANTS:
        raise ContractError([f"input_variant must be one of {', '.join(INPUT_VARIANTS)}, got {variant!r}"])
    if bench not in SYNTHETIC_BENCHES:
        raise ContractError(
            [f"input_variant applies to synthetic benchmarks only ({', '.join(sorted(SYNTHETIC_BENCHES))}), not {bench}"]
        )


def apply_raw(ctx: BuildContext) -> None:
    """Drop the simulated reads so the ``read_depth`` colouring writes no ``sample`` layer."""
    ctx.reads = None
    ctx.samples = None


def _rc(sequence: str) -> str:
    return sequence.translate(_COMPLEMENT)[::-1]


def _first_branch_groups(graph: CfaGraph, paths: list[list[str]]) -> list[int] | None:
    """Group paths by which successor they take at the first node where paths diverge.

    The grouping is done inside each connected component, so every bubble of a
    graph made of separate bubbles is split. The successor with the lower sorted
    index goes to group 0, the others to group 1, so the two branches of a
    bubble are read by different samples. A component whose paths never diverge
    gets group 0 for its even-numbered paths and group 1 for the odd-numbered
    ones. ``None`` when no path diverges anywhere.
    """
    outgoing: dict[str, list[str]] = {}
    neighbours: dict[str, set[str]] = {}
    for edge in graph.edges:
        source, target = str(edge["source"]), str(edge["target"])
        outgoing.setdefault(source, []).append(target)
        neighbours.setdefault(source, set()).add(target)
        neighbours.setdefault(target, set()).add(source)
    for outgoing_list in outgoing.values():
        outgoing_list.sort()

    def component(node: str) -> frozenset[str]:
        seen = {node}
        stack = [node]
        while stack:
            current = stack.pop()
            for nxt in neighbours.get(current, ()):
                if nxt not in seen:
                    seen.add(nxt)
                    stack.append(nxt)
        return frozenset(seen)

    groups: list[int | None] = [None] * len(paths)
    by_component: dict[frozenset[str], list[int]] = {}
    for index, path in enumerate(paths):
        by_component.setdefault(component(path[0]), []).append(index)
    diverged = False
    for members in by_component.values():
        local = _component_groups([paths[i] for i in members], outgoing)
        if local is None:
            for order, i in enumerate(members):
                groups[i] = order % 2
        else:
            diverged = True
            for i, g in zip(members, local):
                groups[i] = g
    if not diverged:
        return None
    return [0 if g is None else g for g in groups]


def _component_groups(paths: list[list[str]], outgoing: dict[str, list[str]]) -> list[int] | None:
    depth = max(len(path) for path in paths)
    for i in range(depth - 1):
        choices = {path[i + 1] for path in paths if len(path) > i + 1 and len(outgoing.get(path[i], [])) > 1}
        if len(choices) > 1:
            groups = []
            for path in paths:
                if len(path) <= i + 1:
                    groups.append(0)
                    continue
                order = outgoing[path[i]]
                groups.append(0 if path[i + 1] == order[0] else 1)
            if len(set(groups)) == 2:
                return groups
    return None


def _paths(graph: CfaGraph, max_paths: int = 4096) -> list[list[str]]:
    """Simple paths that start at a node with in-degree 0, or all simple paths when every node has one."""
    outgoing: dict[str, list[str]] = {}
    indegree: dict[str, int] = {str(row["node_id"]): 0 for row in graph.nodes}
    for edge in graph.edges:
        outgoing.setdefault(str(edge["source"]), []).append(str(edge["target"]))
        indegree[str(edge["target"])] = indegree.get(str(edge["target"]), 0) + 1
    starts = sorted(node for node, degree in indegree.items() if degree == 0) or sorted(indegree)
    paths: list[list[str]] = []

    def walk(path: list[str]) -> None:
        if len(paths) >= max_paths:
            return
        extended = False
        for nxt in sorted(outgoing.get(path[-1], [])):
            if nxt in path:
                continue
            extended = True
            walk([*path, nxt])
        if not extended and len(path) > 1:
            paths.append(path)

    for start in starts:
        walk([start])
    if not paths:
        paths = [[node] for node in sorted(indegree)]
    return paths


def _molecule(graph: CfaGraph, path: list[str]) -> str:
    return "".join(graph.sequences[node] for node in path)


def simulate_conditional_reads(
    graph: CfaGraph,
) -> tuple[dict[str, list[str]], dict[str, list[int]]]:
    """Synthetic reads per conditional sample and the path index of each read.

    Each read is a whole path molecule, forward or reverse. The path index says
    which nodes and edges the read covers, which stays unambiguous when short
    node sequences repeat or are reverse complements of each other.
    """
    paths = _paths(graph)
    molecules = [_molecule(graph, path) for path in paths]
    branch_groups = _first_branch_groups(graph, paths)
    reads: dict[str, list[str]] = {}
    origins: dict[str, list[int]] = {}
    for sample, parity in sorted(SAMPLE_PATH_PARITY.items()):
        rng = random.Random(SEED + parity)
        if branch_groups is not None:
            chosen = [i for i, g in enumerate(branch_groups) if g == parity] or list(range(len(molecules)))
        else:
            chosen = [i for i in range(len(molecules)) if i % 2 == parity] or list(range(len(molecules)))
        sample_reads = []
        sample_origins = []
        for _ in range(READS_PER_SAMPLE):
            index = rng.choice(chosen)
            molecule = molecules[index]
            sample_reads.append(molecule if rng.random() < 0.5 else _rc(molecule))
            sample_origins.append(index)
        reads[sample] = sample_reads
        origins[sample] = sample_origins
    return reads, origins


def _contains(reads: list[str], sequence: str) -> bool:
    rc = _rc(sequence)
    return any(sequence in read or rc in read for read in reads)


def paint_conditional_samples(graph: CfaGraph, outdir: Path) -> CfaGraph:
    """Write the conditional-sample reads under ``reads/`` and paint the ``sample`` layer."""
    reads, origins = simulate_conditional_reads(graph)
    paths = _paths(graph)
    reads_dir = Path(outdir) / "reads"
    reads_dir.mkdir(parents=True, exist_ok=True)
    lines = []
    for sample, sample_reads in sorted(reads.items()):
        for index, read in enumerate(sample_reads):
            lines.append(f"@{sample}_{index}\n{read}\n+\n{'I' * len(read)}\n")
    (reads_dir / "conditional_samples.fastq").write_text("".join(lines), encoding="utf-8")
    covered: dict[str, set[str]] = {sample: set() for sample in reads}
    covered_edges: dict[str, set[tuple[str, str]]] = {sample: set() for sample in reads}
    for sample, sample_origins in origins.items():
        for index in sample_origins:
            path = paths[index]
            covered[sample].update(path)
            covered_edges[sample].update(zip(path, path[1:]))
    node_values = {
        str(row["node_id"]): [s for s in sorted(reads) if str(row["node_id"]) in covered[s]] for row in graph.nodes
    }
    edge_values = {
        str(edge["edge_id"]): [
            s for s in sorted(reads) if (str(edge["source"]), str(edge["target"])) in covered_edges[s]
        ]
        for edge in graph.edges
    }
    return paint_namespace(graph, node_values, edge_values, namespace="sample", operation="merge")
