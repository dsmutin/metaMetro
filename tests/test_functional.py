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


def test_functional_output_passes_validate_cfa_dump_and_decaying(tmp_path: Path) -> None:
    """#303 B1 regression: coloured CFA passes validate_cfa, dump_cfa, and downstream colour_decaying."""
    from metametro.contracts.decaying import colour_decaying
    from metametro.formats.cfa.io import dump_cfa, load_cfa
    from metametro.formats.cfa.validator import validate_cfa

    cfa = mock_cfa()
    cdbg = cfa_to_cdbg(cfa)
    u0 = cdbg.unitigs[0]
    tsv = tmp_path / "hits.tsv"
    tsv.write_text(
        f"{u0.unitig_id}\tUniRef90_OK\t72.0\t40\t10\t0\t1\t120\t1\t40\t1e-12\t95.0\n"
        f"{u0.unitig_id}\tUniRef90_BAD_EVAL\t99.0\t40\t0\t0\t1\t120\t1\t40\t0.5\t200.0\n"
        f"{u0.unitig_id}\tUniRef90_BAD_PIDENT\t10.0\t40\t36\t0\t1\t120\t1\t40\t1e-30\t250.0\n",
        encoding="utf-8",
    )
    coloured = colour_by_functional_annotation(cfa, hits_tsv=tsv, max_evalue=1e-5, min_pident=30.0)
    # Must pass strict CFA 1.0 validation and round-trip dump/load
    validate_cfa(coloured)
    out_dir = tmp_path / "cfa_out"
    dump_cfa(coloured, out_dir)
    reloaded = load_cfa(out_dir)
    validate_cfa(reloaded)
    # Only UniRef90_OK survives evalue and pident filters (kills filter-removal mutations)
    func_vals = [r["value"] for r in (reloaded.colors or []) if r["namespace"] == "functional"]
    assert func_vals == ["UniRef90_OK"]
    # Downstream decaying must succeed on top of functional colouring
    decayed = colour_decaying(reloaded)
    validate_cfa(decayed)


def test_functional_error_paths_malformed_tsv_missing_db_and_nonzero_exit(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """#303: malformed TSV, missing DB, and non-zero diamond exit all raise ContractError."""
    import subprocess

    bad = tmp_path / "bad.tsv"
    bad.write_text("u0\tUniRef90_1\t80.0\n", encoding="utf-8")
    with pytest.raises(ContractError, match="expected >= 12"):
        parse_diamond_outfmt6(bad)

    monkeypatch.setattr(shutil, "which", lambda name: "/usr/bin/diamond" if name == "diamond" else shutil.which(name))
    with pytest.raises(ContractError, match="database not found"):
        run_diamond_blastx(tmp_path / "q.fa", tmp_path / "missing.dmnd", tmp_path / "out.tsv")

    db = tmp_path / "ok.dmnd"
    db.write_bytes(b"dmnd")
    q = tmp_path / "q.fa"
    q.write_text(">u0\nACGT\n", encoding="utf-8")
    monkeypatch.setattr(
        subprocess,
        "run",
        lambda *a, **kw: subprocess.CompletedProcess(a[0], 2, stdout="", stderr="boom"),
    )
    with pytest.raises(ContractError, match="diamond blastx failed"):
        run_diamond_blastx(q, db, tmp_path / "out.tsv")
