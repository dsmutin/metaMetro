"""Mandatory tests for Contract 4 colouring split/merge policies (#327)."""

from __future__ import annotations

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
    assert namespace_policy("composition") == DISCRETE_POLICY
    assert namespace_policy("decaying") == WEIGHTED_POLICY
    assert namespace_policy("coverage") == WEIGHTED_POLICY
    assert namespace_policy("custom_unknown") == CATEGORICAL_POLICY
    assert "union" in merge_strategies() and "sum" in merge_strategies() and "length_weighted_mean" in merge_strategies()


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
    with pytest.raises(ContractError, match="merge mode"):
        apply_merge(WEIGHTED_POLICY, [1.0, 2.0], mode="other")
    with pytest.raises(ContractError, match="unknown merge strategy"):
        apply_merge(WEIGHTED_POLICY, [1.0, 2.0], strategy="nonexistent")
