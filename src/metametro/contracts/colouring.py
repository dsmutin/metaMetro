"""Contract 4: colour an existing CFA without changing sequence or topology.

Vertices take a sample colour when that sample's read depth on the node is
at least ``min_vertex_depth`` (default 1). Edges take a sample colour when
the junction (k+1)-mer occurs at least ``min_edge_kmer_density`` times in
that sample (default 2). Reads are unstranded: the reverse complement of a
read covers a node, and the reverse complement of a junction counts toward
edge density. Existing colours are combined only through an explicit
``replace``, ``merge``, ``intersect``, or ``subtract`` operation.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Callable, Iterable, Mapping, Sequence

from metametro.errors import ContractError
from metametro.formats.cfa.model import CfaGraph
from metametro.formats.cfa.validator import parse_color_set, validate_cfa

OPERATIONS = ("replace", "merge", "intersect", "subtract")

GOLD_NAMESPACES = frozenset({"taxon"})
"""Colour namespaces that hold gold labels. They are evaluation targets, not
training colours: a bench build moves them to ``ground_truth/`` and the
leakage guard rejects them on a built graph."""


def combine_colors(existing: Iterable[int], incoming: Iterable[int], operation: str) -> list[int]:
    """Combine two colour sets. Unknown operations are rejected."""
    if operation not in OPERATIONS:
        raise ContractError([f"unknown colour_operation: {operation}"])
    left, right = set(existing), set(incoming)
    if operation == "replace":
        return sorted(right)
    if operation == "merge":
        return sorted(left | right)
    if operation == "intersect":
        return sorted(left & right)
    return sorted(left - right)


def _format_colors(color_ids: Sequence[int]) -> str:
    return ",".join(str(color_id) for color_id in color_ids)


def _existing(row: dict[str, str]) -> list[int]:
    raw = row.get("color_set", row.get("colors", ""))
    return parse_color_set(raw)


def colour_cfa(
    cfa: CfaGraph,
    node_colors: Mapping[str, Sequence[int]] | None = None,
    edge_colors: Mapping[str, Sequence[int]] | None = None,
    *,
    operation: str,
    colors: list[dict[str, str]] | None = None,
    target: Sequence[str] = ("node", "edge"),
) -> CfaGraph:
    """Return a new CFA with an updated colour layer.

    ``operation`` is required whenever the graph already has a colour set,
    and it is also required here so callers cannot rely on a silent default.
    Topology and sequences are copied unchanged.
    """
    validate_cfa(cfa)
    if operation not in OPERATIONS:
        raise ContractError([f"unknown colour_operation: {operation}"])
    unknown_targets = [name for name in target if name not in {"node", "edge"}]
    if unknown_targets:
        raise ContractError([f"unknown colour target: {', '.join(unknown_targets)}"])
    nodes = [dict(row) for row in cfa.nodes]
    edges = [dict(row) for row in cfa.edges]
    if "node" in target and node_colors is not None:
        for row in nodes:
            incoming = node_colors.get(row["node_id"], _existing(row) if operation != "replace" else [])
            if row["node_id"] not in node_colors and operation == "replace":
                incoming = []
            row["color_set"] = _format_colors(combine_colors(_existing(row), incoming, operation))
            row.pop("colors", None)
    if "edge" in target and edge_colors is not None:
        for row in edges:
            if row["edge_id"] not in edge_colors and operation == "replace":
                incoming: Sequence[int] = []
            else:
                incoming = edge_colors.get(row["edge_id"], _existing(row))
            row["color_set"] = _format_colors(combine_colors(_existing(row), incoming, operation))
            row.pop("colors", None)
    metadata = dict(cfa.metadata)
    features = dict(metadata.get("features") or {})
    node_features = dict(features.get("node") or {})
    edge_features = dict(features.get("edge") or {})
    if "node" in target and node_colors is not None:
        node_features["color_set"] = "color_set"
    if "edge" in target and edge_colors is not None:
        edge_features["color_set"] = "color_set"
    features["node"] = node_features
    features["edge"] = edge_features
    metadata["features"] = features
    metadata["colour_operation"] = operation
    metadata["colour_target"] = list(target)
    node_header = list(cfa.node_header)
    edge_header = list(cfa.edge_header)
    if "color_set" in (nodes[0] if nodes else {}) and "color_set" not in node_header:
        node_header.append("color_set")
    if edges and "color_set" in edges[0] and "color_set" not in edge_header:
        edge_header.append("color_set")
    graph = CfaGraph(
        metadata=metadata,
        sequences=dict(cfa.sequences),
        nodes=nodes,
        edges=edges,
        colors=colors if colors is not None else (None if cfa.colors is None else [dict(row) for row in cfa.colors]),
        labels=None if cfa.labels is None else [dict(row) for row in cfa.labels],
        node_header=node_header,
        edge_header=edge_header,
    )
    graph.colouring_classes = None if cfa.colouring_classes is None else [dict(row) for row in cfa.colouring_classes]
    graph.color_relations = None if cfa.color_relations is None else [dict(row) for row in cfa.color_relations]
    graph.color_weights = None if cfa.color_weights is None else [dict(row) for row in cfa.color_weights]
    from metametro.contracts.color_weights import drop_weights_outside_colours

    drop_weights_outside_colours(graph, kind="cfa")
    validate_cfa(graph)
    return graph


_COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def _reverse_complement(sequence: str) -> str:
    return sequence.translate(_COMPLEMENT)[::-1]


def _oriented_sequence(sequence: str, strand: str) -> str:
    if strand == "-":
        return _reverse_complement(sequence)
    return sequence


def _junction(cfa: CfaGraph, row: dict[str, str], k: int) -> str:
    """Junction (k+1)-mer. A '-' endpoint uses the reverse complement."""
    orientation = row.get("orientation") or "++"
    if orientation not in {"++", "+-", "-+", "--"}:
        raise ContractError([f"edge {row.get('edge_id', '')} has orientation {orientation!r}"])
    source = _oriented_sequence(cfa.sequences[row["source"]], orientation[0])
    target = _oriented_sequence(cfa.sequences[row["target"]], orientation[1])
    if len(source) < k or len(target) < k:
        raise ContractError([f"edge {row['edge_id']} is shorter than k"])
    return source[-k:] + target[k - 1]


def _either_strand_count(counts: dict[str, int], motif: str) -> int:
    """Occurrences of ``motif`` plus its reverse complement, without double-counting a palindrome."""
    observed = counts.get(motif, 0)
    flipped = _reverse_complement(motif)
    if flipped != motif:
        observed += counts.get(flipped, 0)
    return observed


def _colour_kmers(cfa, by_sample, samples, sample_index, k, min_vertex_depth, min_edge_kmer_density):
    """Same depth and density rules, scanned once per read."""
    present: dict[str, dict[str, int]] = {sample: {} for sample in samples}
    density: dict[str, dict[str, int]] = {sample: {} for sample in samples}
    short_reads: dict[str, list[str]] = {}
    for sample, sample_reads in by_sample.items():
        seen_counts: dict[str, int] = {}
        junction_counts: dict[str, int] = {}
        for read in sample_reads:
            if 0 < len(read) < k:
                short_reads.setdefault(sample, []).append(read)
                continue
            if len(read) >= k:
                seen: set[str] = set()
                for index in range(len(read) - k + 1):
                    kmer = read[index : index + k]
                    seen.add(kmer)
                    seen.add(_reverse_complement(kmer))
                for kmer in seen:
                    seen_counts[kmer] = seen_counts.get(kmer, 0) + 1
            if len(read) >= k + 1:
                for index in range(len(read) - k):
                    motif = read[index : index + k + 1]
                    junction_counts[motif] = junction_counts.get(motif, 0) + 1
        present[sample] = seen_counts
        density[sample] = junction_counts
    node_assignment = {}
    for row in cfa.nodes:
        sequence = cfa.sequences[row["node_id"]]
        node_assignment[row["node_id"]] = [
            sample_index[sample]
            for sample in samples
            if present[sample].get(sequence, 0)
            + sum(_read_covers(read, sequence) for read in short_reads.get(sample, []))
            >= min_vertex_depth
        ]
    edge_assignment = {}
    for row in cfa.edges:
        junction = _junction(cfa, row, k)
        edge_assignment[row["edge_id"]] = [
            sample_index[sample]
            for sample in samples
            if _either_strand_count(density[sample], junction) >= min_edge_kmer_density
        ]
    return node_assignment, edge_assignment


def _read_covers(read: str, sequence: str) -> bool:
    """True when the read or its reverse complement covers the node sequence."""
    if read == "":
        return False
    flipped = _reverse_complement(read)
    if len(read) >= len(sequence):
        return sequence in read or sequence in flipped
    return read in sequence or flipped in sequence


def _colour_general(cfa, by_sample, samples, sample_index, k, min_vertex_depth, min_edge_kmer_density):
    """Depth and density rules when node length is not exactly k."""
    node_assignment: dict[str, list[int]] = {}
    for row in cfa.nodes:
        node_id = row["node_id"]
        sequence = cfa.sequences[node_id]
        chosen = []
        for sample in samples:
            depth = sum(_read_covers(read, sequence) for read in by_sample[sample])
            if depth >= min_vertex_depth:
                chosen.append(sample_index[sample])
        node_assignment[node_id] = chosen
    edge_assignment: dict[str, list[int]] = {}
    for row in cfa.edges:
        junction = _junction(cfa, row, k)
        flipped = _reverse_complement(junction)
        motifs = (junction,) if flipped == junction else (junction, flipped)
        chosen = []
        for sample in samples:
            observed = sum(_count_motif(read, motif) for read in by_sample[sample] for motif in motifs)
            if observed >= min_edge_kmer_density:
                chosen.append(sample_index[sample])
        edge_assignment[row["edge_id"]] = chosen
    return node_assignment, edge_assignment


def _count_motif(text: str, motif: str) -> int:
    if motif == "":
        return 0
    count = 0
    start = 0
    while True:
        found = text.find(motif, start)
        if found < 0:
            return count
        count += 1
        start = found + 1


def paint_namespace(
    cfa: CfaGraph,
    node_values: Mapping[str, Sequence[str]],
    edge_values: Mapping[str, Sequence[str]] | None = None,
    *,
    namespace: str,
    operation: str = "merge",
    values: Sequence[str] | None = None,
) -> CfaGraph:
    """Add one colour namespace with fresh ids that do not collide.

    ``node_values`` and ``edge_values`` map graph ids to colour value strings.
    ``replace`` drops other namespaces. ``merge`` keeps them and appends.
    """
    if not isinstance(namespace, str) or namespace == "" or any(char.isspace() for char in namespace):
        raise ContractError([f"colour namespace must be a non-empty token, got {namespace!r}"])
    if operation == "replace":
        existing: list[dict[str, str]] = []
    else:
        existing = [dict(row) for row in cfa.colors or []]
    used = {int(row["color_id"]) for row in existing}
    next_id = (max(used) + 1) if used else 0
    index: dict[str, int] = {}
    extra: list[dict[str, str]] = []
    for token in list(values or []):
        name = str(token)
        if name not in index:
            index[name] = next_id
            extra.append({"color_id": str(next_id), "namespace": namespace, "value": name})
            next_id += 1
    for mapping in (node_values, edge_values or {}):
        for values in mapping.values():
            for value in values:
                token = str(value)
                if token not in index:
                    index[token] = next_id
                    extra.append({"color_id": str(next_id), "namespace": namespace, "value": token})
                    next_id += 1
    node_ids = {node_id: [index[str(value)] for value in values] for node_id, values in node_values.items()}
    edge_ids = None
    target: tuple[str, ...] = ("node",)
    if edge_values is not None:
        edge_ids = {edge_id: [index[str(value)] for value in values] for edge_id, values in edge_values.items()}
        target = ("node", "edge")
    return colour_cfa(
        cfa,
        node_ids,
        edge_ids,
        operation=operation,
        colors=existing + extra,
        target=target,
    )


def accession_from_read_id(read_id: str) -> str:
    """Return the InSilicoSeq accession prefix (``GCF_001549955``)."""
    token = read_id.split("_", 2)
    if len(token) < 2:
        raise ContractError([f"read id has no accession: {read_id}"])
    return f"{token[0]}_{token[1]}"


def colour_by_read_accessions(
    cfa: CfaGraph,
    reads: Sequence[tuple[str, str, str]],
    *,
    min_vertex_depth: int = 1,
    min_edge_kmer_density: int = 2,
    operation: str = "merge",
) -> CfaGraph:
    """Colour by genome accession parsed from each read id, not from sample id.

    Simulated genome ids are evaluation labels. Do not auto-apply this
    colouring on a benchmark whose accessions are those labels.
    """
    remapped = [(read_id, accession_from_read_id(read_id), sequence) for read_id, _sample, sequence in reads]
    accessions = sorted({sample for _read_id, sample, _sequence in remapped})
    return colour_by_reads(
        cfa,
        remapped,
        accessions,
        min_vertex_depth=min_vertex_depth,
        min_edge_kmer_density=min_edge_kmer_density,
        operation=operation,
        namespace="accession",
    )


def colour_by_reads(
    cfa: CfaGraph,
    reads: Sequence[tuple[str, str, str]],
    samples: Sequence[str],
    *,
    min_vertex_depth: int = 1,
    min_edge_kmer_density: int = 2,
    operation: str = "replace",
    namespace: str = "sample",
) -> CfaGraph:
    """Colour nodes by read depth and edges by junction (k+1)-mer density.

    ``graph_type`` is not restricted. The graph must declare integer ``k``,
    because depth and junction density are counted in k-mers.

    ``reads`` entries are ``(read_id, sample_id, sequence)``. ``read_id`` is
    accepted so callers can keep provenance; it is not used as a colour.
    Samples absent from a node or edge contribute no colour. Depth is not
    imputed. ``namespace`` defaults to ``sample``. Merge onto an existing
    dictionary allocates fresh colour ids so namespaces do not collide.
    """
    if min_vertex_depth < 1 or min_edge_kmer_density < 1:
        raise ContractError(["colour thresholds must be >= 1"])
    raw_k = cfa.metadata.get("k")
    if not isinstance(raw_k, int) or isinstance(raw_k, bool) or raw_k <= 0:
        raise ContractError(["read colouring requires integer k > 0"])
    k = raw_k
    sample_index = {sample: index for index, sample in enumerate(samples)}
    for _, sample_id, _ in reads:
        if sample_id not in sample_index:
            raise ContractError([f"read sample {sample_id} is not in the colour dictionary"])
    by_sample: dict[str, list[str]] = {sample: [] for sample in samples}
    for _, sample_id, sequence in reads:
        by_sample[sample_id].append(sequence.upper())
    kmer_nodes = all(len(cfa.sequences[row["node_id"]]) == k for row in cfa.nodes)
    if kmer_nodes:
        node_assignment, edge_assignment = _colour_kmers(
            cfa,
            by_sample,
            samples,
            sample_index,
            k,
            min_vertex_depth,
            min_edge_kmer_density,
        )
    else:
        node_assignment, edge_assignment = _colour_general(
            cfa,
            by_sample,
            samples,
            sample_index,
            k,
            min_vertex_depth,
            min_edge_kmer_density,
        )
    node_values = {
        node_id: [samples[color_id] for color_id in color_ids]
        for node_id, color_ids in node_assignment.items()
    }
    edge_values = {
        edge_id: [samples[color_id] for color_id in color_ids]
        for edge_id, color_ids in edge_assignment.items()
    }
    return paint_namespace(
        cfa,
        node_values,
        edge_values,
        namespace=namespace,
        operation=operation,
        values=list(samples),
    )


VALUE_KINDS = ("categorical", "discrete", "weighted")
SPLIT_POLICIES = ("copy", "proportional")


def _to_finite_float(value: Any, label: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ContractError([f"{label} must be a finite real number, got {value!r}"])
    num = float(value)
    if not (num == num and abs(num) != float("inf")):
        raise ContractError([f"{label} must be finite, got {value!r}"])
    return num


@dataclass(frozen=True)
class ColouringPolicy:
    """Type and split/merge contract for a colouring namespace.

    ``value_kind`` declares whether values are ``categorical``, ``discrete``,
    or ``weighted`` (continuous). ``split`` declares how a value behaves when
    a node or bubble is split (``copy`` or ``proportional``). ``merge_parallel``
    and ``merge_adjacent`` name merge strategies registered in the merge
    strategy registry (external callers may register custom strategies such as
    Bayesian combiners and pass them via ``strategy=`` or a custom policy).
    """

    value_kind: str
    split: str
    merge_parallel: str
    merge_adjacent: str

    def __post_init__(self) -> None:
        errors: list[str] = []
        if self.value_kind not in VALUE_KINDS:
            errors.append(f"unknown value_kind: {self.value_kind!r}")
        if self.split not in SPLIT_POLICIES:
            errors.append(f"unknown split policy: {self.split!r}")
        if self.value_kind in {"categorical", "discrete"} and self.split == "proportional":
            errors.append(f"split='proportional' is only valid for value_kind='weighted', got {self.value_kind!r}")
        if not self.merge_parallel or not isinstance(self.merge_parallel, str):
            errors.append("merge_parallel must be a non-empty strategy name")
        if not self.merge_adjacent or not isinstance(self.merge_adjacent, str):
            errors.append("merge_adjacent must be a non-empty strategy name")
        if errors:
            raise ContractError(errors)


CATEGORICAL_POLICY = ColouringPolicy(
    value_kind="categorical",
    split="copy",
    merge_parallel="union",
    merge_adjacent="union",
)
DISCRETE_POLICY = ColouringPolicy(
    value_kind="discrete",
    split="copy",
    merge_parallel="union",
    merge_adjacent="union",
)
WEIGHTED_POLICY = ColouringPolicy(
    value_kind="weighted",
    split="proportional",
    merge_parallel="sum",
    merge_adjacent="length_weighted_mean",
)

NAMESPACE_POLICIES: dict[str, ColouringPolicy] = {
    "taxon": CATEGORICAL_POLICY,
    "sample": CATEGORICAL_POLICY,
    "composition": DISCRETE_POLICY,
    "kraken2": CATEGORICAL_POLICY,
    "kaiju": CATEGORICAL_POLICY,
    "metax": CATEGORICAL_POLICY,
    "decaying": CATEGORICAL_POLICY,
    "accession": CATEGORICAL_POLICY,
    "coverage": DISCRETE_POLICY,
    "entropy": DISCRETE_POLICY,
    "edge_average": CATEGORICAL_POLICY,
    "edge_decaying": CATEGORICAL_POLICY,
}


def namespace_policy(namespace: str) -> ColouringPolicy:
    """Return the ``ColouringPolicy`` for ``namespace`` (defaults to ``CATEGORICAL_POLICY``)."""
    if not namespace or not isinstance(namespace, str):
        raise ContractError(["namespace must be a non-empty string"])
    return NAMESPACE_POLICIES.get(namespace, CATEGORICAL_POLICY)


MergeFn = Callable[[Sequence[Any], Sequence[float] | None], Any]


def _merge_union(values: Sequence[Any], _weights: Sequence[float] | None = None) -> list[Any]:
    items: set[Any] = set()
    for value in values:
        if isinstance(value, (set, frozenset, list, tuple)):
            items.update(value)
        elif value is not None:
            items.add(value)
    return sorted(items)


def _merge_sum(values: Sequence[Any], _weights: Sequence[float] | None = None) -> float:
    return float(sum(_to_finite_float(v, "sum value") for v in values))


def _merge_length_weighted_mean(values: Sequence[Any], weights: Sequence[float] | None = None) -> float:
    nums = [_to_finite_float(v, "length_weighted_mean value") for v in values]
    if not nums:
        raise ContractError(["length_weighted_mean requires at least one value"])
    if weights is None:
        return float(sum(nums) / len(nums))
    if len(weights) != len(nums):
        raise ContractError(["length_weighted_mean requires weights of the same length as values"])
    w = [_to_finite_float(x, "length_weighted_mean weight") for x in weights]
    if any(x < 0 for x in w):
        raise ContractError(["length_weighted_mean weights must be non-negative"])
    total = sum(w)
    if total <= 0:
        raise ContractError(["length_weighted_mean weights must sum to > 0"])
    return float(sum(v * wt for v, wt in zip(nums, w)) / total)


_MERGE_STRATEGIES: dict[str, MergeFn] = {
    "union": _merge_union,
    "sum": _merge_sum,
    "length_weighted_mean": _merge_length_weighted_mean,
}
_BUILTIN_MERGE_STRATEGIES = frozenset(_MERGE_STRATEGIES)


def register_merge_strategy(name: str, fn: MergeFn) -> None:
    """Register a pluggable merge strategy by ``name``. Built-in strategies cannot be overwritten."""
    if not isinstance(name, str) or not name or any(ch.isspace() for ch in name):
        raise ContractError([f"merge strategy name must be a non-empty token, got {name!r}"])
    if name in _BUILTIN_MERGE_STRATEGIES:
        raise ContractError([f"cannot overwrite built-in merge strategy: {name}"])
    if not callable(fn):
        raise ContractError([f"merge strategy {name!r} must be callable"])
    _MERGE_STRATEGIES[name] = fn


def unregister_merge_strategy(name: str) -> None:
    """Remove a custom merge strategy. Built-in strategies cannot be removed."""
    if name in _BUILTIN_MERGE_STRATEGIES:
        raise ContractError([f"cannot unregister built-in merge strategy: {name}"])
    _MERGE_STRATEGIES.pop(name, None)


def get_merge_strategy(name: str) -> MergeFn:
    """Look up a registered merge strategy by ``name``."""
    if name not in _MERGE_STRATEGIES:
        raise ContractError([f"unknown merge strategy: {name}"])
    return _MERGE_STRATEGIES[name]


def merge_strategies() -> tuple[str, ...]:
    """Return registered merge strategy names in sorted order."""
    return tuple(sorted(_MERGE_STRATEGIES))


def apply_split(
    policy: ColouringPolicy,
    value: Any,
    *,
    parts: int = 2,
    fractions: Sequence[float] | None = None,
) -> list[Any]:
    """Split ``value`` according to ``policy.split`` (``copy`` or ``proportional``)."""
    if fractions is not None:
        fracs = [_to_finite_float(f, "fraction") for f in fractions]
        if not fracs or any(f < 0 for f in fracs) or sum(fracs) <= 0:
            raise ContractError(["fractions must be non-empty, non-negative, and sum to > 0"])
        total = sum(fracs)
        norm = [f / total for f in fracs]
    else:
        if isinstance(parts, bool) or not isinstance(parts, int) or parts < 1:
            raise ContractError([f"parts must be an integer >= 1, got {parts!r}"])
        norm = [1.0 / parts] * parts

    if policy.split == "copy":
        out: list[Any] = []
        for _ in norm:
            if isinstance(value, list):
                out.append(list(value))
            elif isinstance(value, set):
                out.append(set(value))
            elif isinstance(value, dict):
                out.append(dict(value))
            else:
                out.append(value)
        return out
    # proportional
    num = _to_finite_float(value, "proportional split value")
    return [num * f for f in norm]


def apply_merge(
    policy: ColouringPolicy,
    values: Sequence[Any],
    *,
    mode: str = "parallel",
    weights: Sequence[float] | None = None,
    strategy: str | None = None,
) -> Any:
    """Merge ``values`` using ``policy`` (or an explicit pluggable ``strategy``).

    ``mode`` selects ``policy.merge_parallel`` (``"parallel"``) or
    ``policy.merge_adjacent`` (``"adjacent"``).
    """
    if mode not in {"parallel", "adjacent"}:
        raise ContractError([f"unknown merge mode: {mode!r}; expected 'parallel' or 'adjacent'"])
    chosen = strategy if strategy is not None else (policy.merge_parallel if mode == "parallel" else policy.merge_adjacent)
    fn = get_merge_strategy(chosen)
    return fn(values, weights)
