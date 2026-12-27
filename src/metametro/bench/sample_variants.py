"""Raw and enriched input variants of the synthetic in-process benchmarks (#1175).

* ``raw``: the graph carries only its generated ``coverage``; no ``sample`` layer.
* ``enriched``: a ``sample`` layer from synthetic reads. On ``synthetic_reads_2``
  and ``bubble_reads_2`` this is the ``read_depth`` colouring of their simulated
  reads. On the hand-built ``bubble_*`` graphs, conditional samples are simulated
  from the graph sequence: every simple path through the graph is a synthetic
  molecule. Inside each connected component the i-th path is read by
  ``sample_<i>``, and every path gets ``READS_PER_PATH`` reads, so every node
  and edge is covered and every branch of a two- or three-branch bubble gets
  its own sample. A node or edge gets a sample colour when at least one read of
  that sample was drawn from a path that traverses it. Each read is a whole
  path, so this is the path the read came from; matching by sequence
  containment would be ambiguous because some node sequences are reverse
  complements of others.

The reads are simulated from the graph sequences and topology only. Nothing is
read from ``ground_truth/`` or from gold colours.
"""

from __future__ import annotations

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

# Reads written for every path through the graph.
READS_PER_PATH = 4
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


def _component_of(graph: CfaGraph) -> dict[str, int]:
    """Connected-component index of every node, numbered by the smallest node id in the component."""
    neighbours: dict[str, set[str]] = {str(row["node_id"]): set() for row in graph.nodes}
    for edge in graph.edges:
        source, target = str(edge["source"]), str(edge["target"])
        neighbours[source].add(target)
        neighbours[target].add(source)
    component: dict[str, int] = {}
    index = 0
    for start in sorted(neighbours):
        if start in component:
            continue
        stack = [start]
        component[start] = index
        while stack:
            current = stack.pop()
            for nxt in neighbours[current]:
                if nxt not in component:
                    component[nxt] = index
                    stack.append(nxt)
        index += 1
    return component


def path_samples(graph: CfaGraph, paths: list[list[str]]) -> list[str]:
    """Conditional sample of every path: ``sample_<i>`` for the i-th path of its component.

    Paths are ordered as ``_paths`` returns them. Each branch path of a bubble,
    including every branch of a three-branch bubble, therefore gets its own
    sample, and every path gets reads.
    """
    component = _component_of(graph)
    seen: dict[int, int] = {}
    samples = []
    for path in paths:
        c = component[path[0]]
        rank = seen.get(c, 0)
        seen[c] = rank + 1
        samples.append(f"sample_{rank}")
    return samples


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

    Every path gets ``READS_PER_PATH`` reads, alternating forward and reverse.
    Each read is a whole path molecule, so the path index says which nodes and
    edges the read covers.
    """
    paths = _paths(graph)
    samples = path_samples(graph, paths)
    reads: dict[str, list[str]] = {}
    origins: dict[str, list[int]] = {}
    for index, (path, sample) in enumerate(zip(paths, samples)):
        molecule = _molecule(graph, path)
        for n in range(READS_PER_PATH):
            reads.setdefault(sample, []).append(molecule if n % 2 == 0 else _rc(molecule))
            origins.setdefault(sample, []).append(index)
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
            covered_edges[sample].update((a, b) for a in path for b in path if a != b)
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
