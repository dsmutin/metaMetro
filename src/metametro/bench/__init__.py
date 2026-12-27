"""Benchmark construction and scoring."""

from metametro.bench.build import BuildResult, build, check_ready
from metametro.bench.ground_truth import (
    GoldBubble,
    GoldLabels,
    load_bench_gold,
    load_bench_gold_all,
    load_bench_gold_bubbles,
    load_bench_gold_cgt,
)
from metametro.bench.registry import canonical_gold, canonical_identity, list_specs, resolve
from metametro.bench.spec import LibrarySpec
from metametro.bench.select import (
    bench_gold_namespaces,
    bench_libraries,
    load_bench_cdbg,
    load_bench_cfa,
    load_bench_cgt,
    load_bench_cgt_with_labels,
    load_bench_states,
    namespaces_for,
)

__all__ = [
    "BuildResult",
    "GoldBubble",
    "GoldLabels",
    "LibrarySpec",
    "bench_gold_namespaces",
    "bench_libraries",
    "build",
    "canonical_gold",
    "canonical_identity",
    "check_ready",
    "list_specs",
    "load_bench_cdbg",
    "load_bench_cfa",
    "load_bench_cgt",
    "load_bench_cgt_with_labels",
    "load_bench_gold",
    "load_bench_gold_all",
    "load_bench_gold_bubbles",
    "load_bench_gold_cgt",
    "load_bench_states",
    "namespaces_for",
    "resolve",
]
