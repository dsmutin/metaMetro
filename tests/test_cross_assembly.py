"""Tests for assembly-on-assembly alignment, gradient colouring, augmentation, and provenance (#307, #317, #302, #204, #333)."""

from __future__ import annotations

import shutil
from pathlib import Path

import pytest

from metametro.bench.colourings import BuildContext, applicable, registered_names
from metametro.bench.leakage import assert_no_target_leak
from metametro.contracts import (
    align_evidence,
    augment_cfa,
    colour_and_augment_by_assembly,
    colour_by_evidence_assembly,
    evidence_chains,
    node_coverage_intervals,
    paint_assembly_source,
    parse_paf,
    render_cross_assembly_dot,
    unaligned_evidence_segments,
)
from metametro.converters.cfa_to_cdbg import cfa_to_cdbg
from metametro.errors import ContractError
from metametro.formats.cfa.model import CfaGraph
from metametro.formats.cfa.validator import validate_cfa

pytestmark = pytest.mark.mandatory


def _toy_base_cfa() -> CfaGraph:
    # Three distinct 30 bp base nodes; only n1 -> n2 exists in base; n2 -> n3 is missing (bridgeable).
    s1 = "ACGTTAGCGATGCTAGGCAATCGTACGTTG"
    s2 = "TTGGCAAATCCGATGGCCTTAGGCAATCCG"
    s3 = "GCTAGGAATCCGTTAGCGAATGGCTAGCAT"
    return CfaGraph(
        metadata={
            "schema_version": "1.0",
            "graph_id": "ont_toy",
            "graph_type": "repeat_graph",
            "k": 15,
            "features": {"node": {}, "edge": {"orientation": "str", "overlap": "int"}},
        },
        sequences={"n1": s1, "n2": s2, "n3": s3},
        nodes=[{"node_id": "n1"}, {"node_id": "n2"}, {"node_id": "n3"}],
        edges=[{"edge_id": "e1", "source": "n1", "target": "n2", "orientation": "++", "overlap": "0"}],
        node_header=["node_id"],
        edge_header=["edge_id", "source", "target", "orientation", "overlap"],
    )


def test_parse_paf_intervals_three_node_chain_and_unaligned(tmp_path: Path) -> None:
    """#307: PAF parsing, overlapping/nested intervals, 3-node mixed-strand chain, and unaligned extraction."""
    paf = tmp_path / "toy.paf"
    # c1 spans n1 (+), n2 (-), n3 (+), plus an overlapping/nested secondary hit on n1, leaving [0, 60) uncovered
    paf.write_text(
        "c1\t260\t60\t90\t+\tn1\t30\t0\t30\t29\t30\t60\ttp:A:P\tde:f:0.0333\n"
        "c1\t260\t65\t80\t+\tn1\t30\t5\t20\t15\t15\t20\ttp:A:S\n"
        "c1\t260\t100\t130\t-\tn2\t30\t0\t30\t30\t30\t60\ttp:A:P\n"
        "c1\t260\t140\t170\t+\tn3\t30\t0\t20\t20\t20\t60\ttp:A:P\n",
        encoding="utf-8",
    )
    table = parse_paf(paf)
    assert len(table.records) == 4
    assert any(not r.is_primary for r in table.records)
    assert table.records[0].identity == pytest.approx(1.0 - 0.0333, abs=1e-4)

    # Overlapping + nested intervals on n1 merge to a single (0, 30)
    ivs = node_coverage_intervals(table)
    assert ivs["n1"] == ((0, 30),)
    assert ivs["n3"] == ((0, 20),)

    # Chain on primary-sorted hits traverses n1 -> n1 -> n2 (-) -> n3 (+) with +- and -+ transitions
    primary_paf = tmp_path / "primary.paf"
    primary_paf.write_text(
        "c1\t260\t60\t90\t+\tn1\t30\t0\t30\t30\t30\t60\ttp:A:P\n"
        "c1\t260\t100\t130\t-\tn2\t30\t0\t30\t30\t30\t60\ttp:A:P\n"
        "c1\t260\t140\t170\t+\tn3\t30\t0\t30\t30\t30\t60\ttp:A:P\n",
        encoding="utf-8",
    )
    ptable = parse_paf(primary_paf)
    chain = evidence_chains(ptable)["c1"]
    assert [c.node_id for c in chain] == ["n1", "n2", "n3"]
    assert [c.transition_orientation for c in chain] == ["+-", "-+", None]
    assert [c.gap_to_next for c in chain] == [10, 10, None]

    # Unaligned segments >= 50 bp: [0, 60) and [170, 260)
    segs = unaligned_evidence_segments(ptable, {"c1": "A" * 260}, min_unaligned=50)
    assert [(s.start, s.end) for s in segs] == [(0, 60), (170, 260)]


def test_parse_paf_rejects_malformed_and_missing_minimap2_raises(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """#307: broken PAF (< 12 columns) and missing minimap2 both raise ContractError."""
    bad = tmp_path / "bad.paf"
    bad.write_text("c1\t100\t0\t50\t+\tn1\n", encoding="utf-8")
    with pytest.raises(ContractError, match="expected >= 12 columns"):
        parse_paf(bad)

    monkeypatch.setattr(shutil, "which", lambda name: None if name == "minimap2" else shutil.which(name))
    with pytest.raises(ContractError, match="minimap2 executable not found on PATH"):
        align_evidence(_toy_base_cfa(), {"c1": "ACGT" * 20}, backend="minimap2", work_dir=tmp_path)


def test_colour_augment_source_and_dot_end_to_end() -> None:
    """#317, #302, #204, #333: gradient colouring, augmentation, assembly_source, DOT export, and non-leakage."""
    base = _toy_base_cfa()
    # Evidence contig c1 covers n1 (+) + n2 (+) + n3 (+) plus a 60 bp evidence-only suffix
    extra = "CCCCCCCCCCGGGGGGGGGGATATATATATCCCCCCCCCCGGGGGGGGGGATATATATAT"
    ev = {"c1": base.sequences["n1"] + "AAAA" + base.sequences["n2"] + "TTTT" + base.sequences["n3"] + extra}

    # Determinism & non-mutation check
    t1 = align_evidence(base, ev, backend="kmer_containment", params={"k": 15})
    t2 = align_evidence(base, ev, backend="kmer_containment", params={"k": 15})
    assert t1 == t2
    assert t1.metadata["method"] == "kmer_containment"
    assert len(base.nodes) == 3

    # #317: topology-preserving gradient colouring registered before decaying
    names = registered_names()
    assert "evidence_assembly" in names
    assert names.index("evidence_assembly") < names.index("decaying")
    coloured = colour_by_evidence_assembly(base, ev, alignment=t1)
    assert len(coloured.nodes) == len(base.nodes)
    assert len(coloured.edges) == len(base.edges)
    assert_no_target_leak(coloured)
    ns_set = {c["namespace"] for c in (coloured.colors or [])}
    assert {"evidence_support", "evidence_group", "evidence_edge"}.issubset(ns_set)

    # #302 + #204 + #333: end-to-end augment + assembly_source + DOT + CDBG
    full = colour_and_augment_by_assembly(
        base,
        ev,
        backend="kmer_containment",
        params={"k": 15},
        min_unaligned=50,
        min_span_count=1,
        base_label="ont",
        evidence_label="illumina",
    )
    validate_cfa(full)
    assert_no_target_leak(full)
    assert len(full.nodes) == 4  # 3 base + 1 evidence-only node
    assert len(full.edges) == 2  # 1 base + 1 bridged edge n2 -> n3
    assert full.metadata["source"]["added_nodes"] == 1
    assert full.metadata["source"]["added_edges"] == 1

    src_vals = {c["value"] for c in (full.colors or []) if c["namespace"] == "assembly_source"}
    assert {"both", "illumina"}.issubset(src_vals)
    dot = render_cross_assembly_dot(full)
    assert "digraph cross_assembly" in dot
    assert "bridged" in dot

    # Transfer to CDBG works cleanly
    cdbg = cfa_to_cdbg(full)
    assert len(cdbg.unitigs) >= 1


@pytest.mark.optional
def test_align_evidence_with_real_minimap2(tmp_path: Path) -> None:
    """#307 optional test: real minimap2 on toy sequences when installed on PATH."""
    if shutil.which("minimap2") is None:
        pytest.skip("minimap2 not installed on PATH")
    base = _toy_base_cfa()
    ev = {"c1": base.sequences["n1"] + base.sequences["n2"]}
    table = align_evidence(base, ev, backend="minimap2", params={"preset": "asm20"}, work_dir=tmp_path)
    assert table.metadata["method"] == "minimap2"
    assert len(table.records) >= 1


def test_phage_species_5_hybrid_bench_spec_and_contract_identity(tmp_path: Path) -> None:
    """#297: phage_species_5_hybrid defines dual ONT + Illumina libraries with deterministic identity."""
    from metametro.bench.data.universal.catalog import external_specs, write_external_contract

    spec = external_specs()["phage_species_5_hybrid"]
    assert spec.assembler == "metaflye+megahit"
    techs = [lib.technology for lib in spec.libraries]
    assert techs == ["ont", "illumina"]
    d1, d2 = tmp_path / "r1", tmp_path / "r2"
    write_external_contract(spec, d1)
    write_external_contract(spec, d2)
    f1 = sorted(p.relative_to(d1).as_posix() for p in d1.rglob("*") if p.is_file())
    f2 = sorted(p.relative_to(d2).as_posix() for p in d2.rglob("*") if p.is_file())
    assert f1 and f1 == f2
    for rel in f1:
        assert (d1 / rel).read_bytes() == (d2 / rel).read_bytes()


def test_score_cross_assembly_measures_bridges_coverage_gain_and_n50() -> None:
    """#205: cross-assembly scorer measures bridge precision, coverage gain, unitig N50, and rejects missing truth."""
    from metametro.bench.scoring.assembly.universal.cross_assembly import score_cross_assembly

    base = _toy_base_cfa()
    extra = "CCCCCCCCCCGGGGGGGGGGATATATATATCCCCCCCCCCGGGGGGGGGGATATATATAT"
    truth_genome = base.sequences["n1"] + "AAAA" + base.sequences["n2"] + "TTTT" + base.sequences["n3"] + extra
    augmented = colour_and_augment_by_assembly(
        base,
        {"c1": truth_genome},
        backend="kmer_containment",
        params={"k": 15},
        min_unaligned=50,
        min_span_count=1,
    )
    metrics = score_cross_assembly(base, augmented, truth_genomes={"phage_1": truth_genome})
    assert metrics.added_nodes == 1
    assert metrics.added_edges == 1
    assert metrics.total_bridges == 1
    assert metrics.correct_bridges == 1
    assert metrics.chimeric_bridges == 0
    assert metrics.bridge_precision == pytest.approx(1.0)
    assert metrics.coverage_gain > 0.0
    assert metrics.augmented_unitig_n50 >= metrics.base_unitig_n50

    with pytest.raises(ContractError, match="non-empty truth_genomes"):
        score_cross_assembly(base, augmented, truth_genomes={})
