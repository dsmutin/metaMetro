"""Mandatory tests for Contract 4 colouring split/merge policies (#327)."""

from __future__ import annotations

import math

import pytest

from metametro.bench.colourings import _REGISTRY, _install_builtins
from metametro.contracts.colouring import (
    CATEGORICAL_POLICY,
    DISCRETE_POLICY,
    NAMESPACE_POLICIES,
    WEIGHTED_POLICY,
    ColouringPolicy,
    apply_merge,
    apply_split,
    merge_strategies,
    namespace_policy,
    register_merge_strategy,
    unregister_merge_strategy,
)
from metametro.errors import ContractError

pytestmark = pytest.mark.mandatory


def test_builtin_colourings_carry_namespace_policies() -> None:
    _install_builtins()
    for name, colouring in _REGISTRY.items():
        if colouring.namespace is None:
            assert colouring.policy is None
        else:
            assert colouring.policy == namespace_policy(colouring.namespace), name
    assert namespace_policy("taxon") == CATEGORICAL_POLICY
    assert namespace_policy("decaying") == CATEGORICAL_POLICY
    assert namespace_policy("composition") == DISCRETE_POLICY
    assert namespace_policy("coverage") == DISCRETE_POLICY
    assert namespace_policy("entropy") == DISCRETE_POLICY
    assert namespace_policy("edge_average") == CATEGORICAL_POLICY
    assert namespace_policy("edge_decaying") == CATEGORICAL_POLICY
    assert namespace_policy("custom_unknown") == CATEGORICAL_POLICY
    assert "union" in merge_strategies() and "sum" in merge_strategies() and "length_weighted_mean" in merge_strategies()


def test_each_namespace_policy_works_on_its_real_colour_values() -> None:
    """Every built-in namespace policy succeeds on the actual value shapes emitted by that colouring."""
    sample_values: dict[str, tuple[list[str], list[str]]] = {
        "taxon": (["562"], ["1280"]),
        "sample": (["s1"], ["s1", "s2"]),
        "composition": (["cluster_0"], ["cluster_1"]),
        "kraken2": (["562"], ["562", "543"]),
        "kaiju": (["1280"], ["1280"]),
        "metax": (["562"], ["562", "4932"]),
        "decaying": (["562"], ["1280"]),
        "accession": (["GCF_0001"], ["GCF_0002"]),
        "coverage": (["bin_0"], ["bin_2"]),
        "entropy": (["bin_1"], ["bin_3"]),
        "edge_average": (["composition:cluster_0"], ["composition:cluster_1"]),
        "edge_decaying": (["composition:cluster_0"], ["composition:cluster_1"]),
    }
    assert set(sample_values) == set(NAMESPACE_POLICIES)
    for ns, (left, right) in sample_values.items():
        pol = namespace_policy(ns)
        parts = apply_split(pol, left, parts=2)
        assert parts == [left, left]
        assert apply_merge(pol, [left, right], mode="parallel") == sorted(set(left) | set(right))
        assert apply_merge(pol, [left, right], mode="adjacent", weights=[10.0, 20.0]) == sorted(set(left) | set(right))


def test_apply_split_copy_and_proportional() -> None:
    parts = apply_split(CATEGORICAL_POLICY, [1, 2], parts=3)
    assert parts == [[1, 2], [1, 2], [1, 2]]
    parts[0].append(99)
    assert parts[1] == [1, 2]

    equal = apply_split(WEIGHTED_POLICY, 10.0, parts=2)
    assert equal == pytest.approx([5.0, 5.0])

    weighted = apply_split(WEIGHTED_POLICY, 10.0, fractions=[1.0, 3.0])
    assert weighted == pytest.approx([2.5, 7.5])


def test_apply_merge_builtin_and_pluggable_strategy() -> None:
    assert apply_merge(CATEGORICAL_POLICY, [{1, 2}, {2, 3}], mode="parallel") == [1, 2, 3]
    assert apply_merge(DISCRETE_POLICY, [[4], [2, 4]], mode="adjacent") == [2, 4]
    assert apply_merge(WEIGHTED_POLICY, [10.0, 20.0], mode="parallel") == pytest.approx(30.0)
    assert apply_merge(WEIGHTED_POLICY, [10.0, 30.0], mode="adjacent", weights=[1.0, 3.0]) == pytest.approx(25.0)

    register_merge_strategy("bayesian_max", lambda vals, _w=None: max(float(v) for v in vals))
    try:
        assert apply_merge(WEIGHTED_POLICY, [0.2, 0.9, 0.5], strategy="bayesian_max") == pytest.approx(0.9)
    finally:
        unregister_merge_strategy("bayesian_max")


def test_colouring_policy_validation_errors() -> None:
    with pytest.raises(ContractError, match="value_kind"):
        ColouringPolicy(value_kind="bad", split="copy", merge_parallel="union", merge_adjacent="union")
    with pytest.raises(ContractError, match="split"):
        ColouringPolicy(value_kind="weighted", split="bad", merge_parallel="sum", merge_adjacent="length_weighted_mean")
    with pytest.raises(ContractError, match="proportional"):
        ColouringPolicy(value_kind="categorical", split="proportional", merge_parallel="union", merge_adjacent="union")
    with pytest.raises(ContractError, match="proportional"):
        ColouringPolicy(value_kind="discrete", split="proportional", merge_parallel="union", merge_adjacent="union")
    with pytest.raises(ContractError, match="built-in"):
        register_merge_strategy("union", lambda vals, _w=None: vals)
    with pytest.raises(ContractError, match="built-in"):
        unregister_merge_strategy("union")
    with pytest.raises(ContractError, match="merge mode"):
        apply_merge(WEIGHTED_POLICY, [1.0, 2.0], mode="other")
    with pytest.raises(ContractError, match="unknown merge strategy"):
        apply_merge(WEIGHTED_POLICY, [1.0, 2.0], strategy="nonexistent")
    with pytest.raises(ContractError, match="at least one value"):
        apply_merge(WEIGHTED_POLICY, [], mode="adjacent")
    with pytest.raises(ContractError, match="sum to > 0"):
        apply_merge(WEIGHTED_POLICY, [1.0, 2.0], mode="adjacent", weights=[0.0, 0.0])
    with pytest.raises(ContractError, match="finite"):
        apply_merge(WEIGHTED_POLICY, [1.0, math.nan], mode="parallel")
    with pytest.raises(ContractError, match="finite"):
        apply_merge(WEIGHTED_POLICY, [1.0, math.inf], mode="adjacent")
    with pytest.raises(ContractError, match="finite"):
        apply_split(WEIGHTED_POLICY, "not_a_number", parts=2)
    with pytest.raises(ContractError, match="integer"):
        apply_split(CATEGORICAL_POLICY, ["a"], parts=True)
