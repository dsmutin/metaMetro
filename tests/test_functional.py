"""Tests for DIAMOND functional annotation colouring (#303)."""

from __future__ import annotations

import shutil
from pathlib import Path

import pytest

pytestmark = pytest.mark.mandatory

from metametro.bench.colourings import BuildContext, applicable, registered_names
from metametro.contracts.functional import (
    colour_by_functional_annotation,
    parse_diamond_outfmt6,
    run_diamond_blastx,
)
from metametro.converters.cfa_to_cdbg import cfa_to_cdbg
from metametro.errors import ContractError
from metametro.fixtures import mock_cfa
from metametro.bench.leakage import assert_no_target_leak


def test_functional_registered_before_decaying() -> None:
    names = registered_names()
    assert "functional" in names
    assert names.index("functional") < names.index("decaying")


def test_functional_colouring_from_precomputed_diamond_tsv(tmp_path: Path) -> None:
    cfa = mock_cfa()
    cdbg = cfa_to_cdbg(cfa)
    u0 = cdbg.unitigs[0]
    # Real 12-column DIAMOND --outfmt 6 lines (including a low-identity hit filtered out and a better bitscore hit)
    tsv = tmp_path / "hits.tsv"
    tsv.write_text(
        f"{u0.unitig_id}\tUniRef90_P001\t62.5\t40\t15\t0\t1\t120\t1\t40\t1e-12\t78.4\n"
        f"{u0.unitig_id}\tUniRef90_P002\t85.0\t45\t6\t0\t1\t135\t1\t45\t2e-20\t112.5\n"
        f"{u0.unitig_id}\tUniRef90_LOW\t18.0\t20\t16\t0\t1\t60\t1\t20\t1e-10\t40.0\n",
        encoding="utf-8",
    )
    parsed = parse_diamond_outfmt6(tsv, max_evalue=1e-5, min_pident=30.0)
    assert parsed[u0.unitig_id].subject_id == "UniRef90_P002"
    assert parsed[u0.unitig_id].bitscore == pytest.approx(112.5)

    coloured = colour_by_functional_annotation(cfa, hits_tsv=tsv)
    assert_no_target_leak(coloured)
    func_colors = [r for r in (coloured.colors or []) if r["namespace"] == "functional"]
    assert [r["value"] for r in func_colors] == ["UniRef90_P002"]
    member_set = set(u0.members)
    by_node = {str(r["node_id"]): r for r in coloured.nodes}
    for nid in member_set:
        assert float(by_node[nid]["functional_bitscore"]) == pytest.approx(112.5)
        assert float(by_node[nid]["functional_pident"]) == pytest.approx(85.0)


def test_functional_unavailable_when_diamond_missing(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(shutil, "which", lambda name: None if name == "diamond" else shutil.which(name))
    db = tmp_path / "uniref90.dmnd"
    db.write_bytes(b"mock")
    cfa = mock_cfa()
    ctx = BuildContext(diamond_db=db, work_dir=tmp_path)
    func_col = next(c for c in applicable(cfa, ctx) if c.name == "functional")
    assert func_col.available(cfa, ctx) is False
    with pytest.raises(ContractError, match="diamond executable not found on PATH"):
        run_diamond_blastx(tmp_path / "q.fa", db, tmp_path / "out.tsv")
