"""Tests for assembly-on-assembly alignment, gradient colouring, augmentation, hybrid bench, and scoring
(#307, #317, #302, #204, #333, #297, #205).
"""

from __future__ import annotations

import shutil
from pathlib import Path

import pytest

from metametro.bench.build import ClassifierInputs, check_ready
from metametro.bench.colourings import BuildContext, applicable, registered_names
from metametro.bench.hybrid import write_hybrid_ground_truth
from metametro.bench.leakage import assert_no_target_leak
from metametro.bench.scoring.assembly.universal.cross_assembly import score_cross_assembly
from metametro.contracts import (
    AlignmentRecord,
    AlignmentTable,
    align_evidence,
    augment_cfa,
    colour_and_augment_by_assembly,
    colour_by_evidence_assembly,
    colour_by_evidence_assembly_with_bridges,
    evidence_chains,
    node_coverage_intervals,
    paint_assembly_source,
    parse_paf,
    render_cross_assembly_dot,
    secondary_alignments,
    unaligned_evidence_segments,
)
from metametro.contracts import filter_colours
from metametro.converters.cdbg_to_cgt import cdbg_to_cgt
from metametro.converters.cfa_to_cdbg import cfa_to_cdbg
from metametro.errors import ContractError
from metametro.formats.cfa.io import dump_cfa, load_cfa
from metametro.formats.cfa.model import CfaGraph
from metametro.formats.cfa.validator import parse_color_set, validate_cfa

pytestmark = pytest.mark.mandatory


def _toy_base_cfa() -> CfaGraph:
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


def _node_ns_values(graph: CfaGraph, namespace: str) -> dict[str, set[str]]:
    cid_to_val = {int(c["color_id"]): str(c["value"]) for c in (graph.colors or []) if c["namespace"] == namespace}
    return {
        str(r["node_id"]): {cid_to_val[c] for c in parse_color_set(str(r.get("color_set", ""))) if c in cid_to_val}
        for r in graph.nodes
    }


def _edge_ns_values(graph: CfaGraph, namespace: str) -> dict[str, set[str]]:
    cid_to_val = {int(c["color_id"]): str(c["value"]) for c in (graph.colors or []) if c["namespace"] == namespace}
    return {
        str(r["edge_id"]): {cid_to_val[c] for c in parse_color_set(str(r.get("color_set", ""))) if c in cid_to_val}
        for r in graph.edges
    }


def test_parse_paf_secondary_exclusion_negative_gap_and_unaligned_boundary(tmp_path: Path) -> None:
    """#307 B1/B2: secondary alignments stay tagged but never enter chains or create false bridges; negative gaps handled."""
    base = _toy_base_cfa()
    paf = tmp_path / "sec.paf"
    # Primary c1->n1 [0,30), secondary c1->n2 [0,30) tp:A:S, primary c1->n3 [30,60)
    paf.write_text(
        "c1\t110\t0\t30\t+\tn1\t30\t0\t30\t29\t30\t60\ttp:A:P\tde:f:0.0333\n"
        "c1\t110\t0\t30\t+\tn2\t30\t0\t30\t25\t30\t0\ttp:A:S\n"
        "c1\t110\t30\t60\t+\tn3\t30\t0\t30\t30\t30\t60\ttp:A:P\n",
        encoding="utf-8",
    )
    table = parse_paf(paf)
    assert len(table.records) == 3
    sec = secondary_alignments(table)
    assert len(sec) == 1 and sec[0].node_id == "n2" and not sec[0].is_primary
    assert table.records[0].identity == pytest.approx(1.0 - 0.0333, abs=1e-4)

    # Secondary hit n2 MUST NOT splice into the primary chain
    chains = evidence_chains(table)
    assert [link.node_id for link in chains["c1"]] == ["n1", "n3"]
    assert chains["c1"][0].gap_to_next == 0
    assert chains["c1"][0].transition_orientation == "++"

    # Exact min_unaligned boundary (50 bp suffix [60, 110) included at min_unaligned=50, excluded at 51)
    ev = {"c1": base.sequences["n1"] + base.sequences["n3"] + ("A" * 50)}
    segs_50 = unaligned_evidence_segments(table, ev, min_unaligned=50)
    assert len(segs_50) == 1 and segs_50[0].start == 60 and segs_50[0].end == 110
    assert unaligned_evidence_segments(table, ev, min_unaligned=51) == ()

    # Augmenting with secondary hit in PAF creates ONLY n1->n3 bridge (never false n1->n2 or n2->n3)
    aug = augment_cfa(base, ev, alignment=table, min_unaligned=50)
    bridged_pairs = {(e["source"], e["target"]) for e in aug.edges if e.get("origin") == "bridged"}
    assert bridged_pairs == {("n1", "n3")}

    # Negative gap between overlapping primary hits is recorded cleanly
    ov_table = AlignmentTable(
        records=(
            AlignmentRecord("c2", 50, 0, 30, "n1", 30, 0, 30, "+", 1.0, 60, True),
            AlignmentRecord("c2", 50, 20, 50, "n3", 30, 0, 30, "+", 1.0, 60, True),
        )
    )
    ov_chains = evidence_chains(ov_table)
    assert [l.node_id for l in ov_chains["c2"]] == ["n1", "n3"]
    assert ov_chains["c2"][0].gap_to_next == -10
    assert ov_chains["c2"][0].overlap_to_next == 10

    with pytest.raises(ContractError):
        parse_paf(tmp_path / "missing.paf")
    bad = tmp_path / "bad.paf"
    bad.write_text("too\tfew\tcols\n", encoding="utf-8")
    with pytest.raises(ContractError):
        parse_paf(bad)


def test_colour_by_evidence_gap_tolerance_orientation_bins_bridges_and_span_count() -> None:
    """#317 B1-B4: gap tolerance, orientation check, support bins, bridge candidates, and evidence_span_count."""
    base = _toy_base_cfa()
    # 1. Huge 5000 bp gap must NOT confirm overlap=0 base edge e1 (n1->n2)
    huge_gap_aln = AlignmentTable(
        records=(
            AlignmentRecord("c1", 5060, 0, 30, "n1", 30, 0, 30, "+", 1.0, 60, True),
            AlignmentRecord("c1", 5060, 5030, 5060, "n2", 30, 0, 30, "+", 1.0, 60, True),
        )
    )
    col_huge, _ = colour_by_evidence_assembly_with_bridges(base, alignment=huge_gap_aln, max_confirm_gap=50)
    assert _edge_ns_values(col_huge, "evidence_edge")["e1"] == set()
    assert col_huge.edges[0]["evidence_span_count"] == "0"

    # 2. Wrong orientation (+- vs base ++) must NOT confirm base edge e1
    wrong_orient_aln = AlignmentTable(
        records=(
            AlignmentRecord("c1", 60, 0, 30, "n1", 30, 0, 30, "+", 1.0, 60, True),
            AlignmentRecord("c1", 60, 30, 60, "n2", 30, 0, 30, "-", 1.0, 60, True),
        )
    )
    col_wrong, _ = colour_by_evidence_assembly_with_bridges(base, alignment=wrong_orient_aln)
    assert _edge_ns_values(col_wrong, "evidence_edge")["e1"] == set()
    assert col_wrong.edges[0]["evidence_span_count"] == "0"

    # 3. Valid confirmation by 2 contigs + bridge candidate n2->n3 + exact support-bin boundaries
    # n1: 30/30 = 1.0 (high); n2: 8/30 = 0.2667 (mid); n3: 7/30 = 0.2333 (low)
    good_aln = AlignmentTable(
        records=(
            AlignmentRecord("c1", 90, 0, 30, "n1", 30, 0, 30, "+", 1.0, 60, True),
            AlignmentRecord("c1", 90, 30, 38, "n2", 30, 0, 8, "+", 1.0, 60, True),
            AlignmentRecord("c1", 90, 40, 47, "n3", 30, 0, 7, "+", 1.0, 60, True),
            AlignmentRecord("c2", 90, 0, 30, "n1", 30, 0, 30, "+", 1.0, 60, True),
            AlignmentRecord("c2", 90, 30, 38, "n2", 30, 0, 8, "+", 1.0, 60, True),
        )
    )
    col_good, cands = colour_by_evidence_assembly_with_bridges(base, alignment=good_aln, max_confirm_gap=50)
    validate_cfa(col_good)
    assert _edge_ns_values(col_good, "evidence_edge")["e1"] == {"confirmed"}
    assert col_good.edges[0]["evidence_span_count"] == "2"
    assert col_good.edges[0]["supporting_contigs"] == "c1,c2"
    sup = _node_ns_values(col_good, "evidence_support")
    assert sup["n1"] == {"high"}
    assert sup["n2"] == {"mid"}
    assert sup["n3"] == {"low"}
    assert len(cands) == 1
    assert cands[0].source == "n2" and cands[0].target == "n3" and cands[0].span_count == 1
    assert cands[0].supporting_contigs == ("c1",)

    # Augmented graph preserves confirmed base edge evidence_span_count == "2" (never overwritten to "0")
    ev = {"c1": "A" * 90, "c2": "A" * 90}
    aug = augment_cfa(base, ev, alignment=good_aln, min_unaligned=200)
    e1_row = next(e for e in aug.edges if e["edge_id"] == "e1")
    assert e1_row["evidence_span_count"] == "2"


def test_augment_cfa_insert_node_overlap_verification_fastg_edges_provenance_and_rerun(tmp_path: Path) -> None:
    """#302 B1-B7: insert node on large gap, overlap match vs ContractError, source_id, FASTG edges, provenance, idempotency."""
    base = _toy_base_cfa()
    # 1. Large gap (200 bp insert between n2 and n3) creates explicit insert node + 2 bridging edges
    insert_seq = ("ACGT" * 50)
    c_ins = base.sequences["n2"] + insert_seq + base.sequences["n3"]
    aug_ins = augment_cfa(base, {"c_ins": c_ins}, backend="kmer_containment", params={"k": 15}, max_direct_gap=50)
    validate_cfa(aug_ins)
    ins_nodes = [r for r in aug_ins.nodes if str(r["node_id"]).startswith("ev_insert_")]
    assert len(ins_nodes) == 1
    ins_id = str(ins_nodes[0]["node_id"])
    assert aug_ins.sequences[ins_id] == insert_seq
    assert ins_nodes[0]["origin"] == "evidence"
    assert ins_nodes[0]["source_id"] == "c_ins:30-230"
    bridged = [e for e in aug_ins.edges if e.get("origin") == "bridged"]
    assert {(e["source"], e["target"]) for e in bridged} == {("n2", ins_id), (ins_id, "n3")}
    assert all(e["supporting_contigs"] == "c_ins" for e in bridged)
    # Provenance checks (#302 B5)
    assert aug_ins.metadata["graph_id"] != base.metadata["graph_id"]
    src_meta = aug_ins.metadata["source"]
    assert src_meta["contract"] == "augment_cfa"
    assert src_meta["contract_version"] == "1.0"
    assert src_meta["parent_graph_id"] == "ont_toy"
    assert src_meta["evidence_graph_id"] != "evidence_assembly"
    assert isinstance(src_meta["added_assemblies"], list) and len(src_meta["added_assemblies"]) == 1

    # 2. Overlapping alignment with matching 10 bp tail/head sets overlap=10; mismatch raises ContractError
    ov_tail = base.sequences["n2"][-10:]
    s3_match = ov_tail + "GCTAGGAATCCGTTAGCGAATGGCTAGCAT"[10:]
    base_ov = CfaGraph(
        metadata=dict(base.metadata),
        sequences={"n1": base.sequences["n1"], "n2": base.sequences["n2"], "n3": s3_match},
        nodes=[{"node_id": "n1"}, {"node_id": "n2"}, {"node_id": "n3"}],
        edges=[{"edge_id": "e1", "source": "n1", "target": "n2", "orientation": "++", "overlap": "0"}],
        node_header=["node_id"],
        edge_header=["edge_id", "source", "target", "orientation", "overlap"],
    )
    ov_aln = AlignmentTable(
        records=(
            AlignmentRecord("c_ov", 50, 0, 30, "n2", 30, 0, 30, "+", 1.0, 60, True),
            AlignmentRecord("c_ov", 50, 20, 50, "n3", 30, 0, 30, "+", 1.0, 60, True),
        )
    )
    aug_ov = augment_cfa(base_ov, {"c_ov": base.sequences["n2"] + s3_match[10:]}, alignment=ov_aln)
    validate_cfa(aug_ov)
    ov_edge = next(e for e in aug_ov.edges if e.get("origin") == "bridged")
    assert ov_edge["overlap"] == "10"

    # Conflicting overlap on original base (n2[-10:] != n3[:10]) MUST raise ContractError
    with pytest.raises(ContractError, match="Conflicting overlap"):
        augment_cfa(base, {"c_ov": "A" * 50}, alignment=ov_aln)

    # 3. FASTG/GFA evidence_graph transfers edges between new evidence nodes (#302 B4)
    u1 = "CCCCCCCCCCGGGGGGGGGGATATATATATCCCCCCCCCCGGGGGGGGGGATATATATAT"
    u2 = "GGGGGGGGGGTTTTTTTTTTACACACACACGGGGGGGGGGTTTTTTTTTTACACACACAC"
    ev_graph = CfaGraph(
        metadata={"schema_version": "1.0", "graph_id": "megahit_ev", "graph_type": "debruijn", "k": 15, "features": {"node": {}, "edge": {"orientation": "str", "overlap": "int"}}},
        sequences={"ec1": u1, "ec2": u2},
        nodes=[{"node_id": "ec1"}, {"node_id": "ec2"}],
        edges=[{"edge_id": "ge1", "source": "ec1", "target": "ec2", "orientation": "++", "overlap": "5"}],
        node_header=["node_id"],
        edge_header=["edge_id", "source", "target", "orientation", "overlap"],
    )
    aug_fg = augment_cfa(base, {"ec1": u1, "ec2": u2}, backend="kmer_containment", params={"k": 15}, min_unaligned=50, evidence_graph=ev_graph)
    validate_cfa(aug_fg)
    assert aug_fg.metadata["source"]["evidence_graph_id"] == "megahit_ev"
    ev_edges = [e for e in aug_fg.edges if e.get("origin") == "evidence"]
    assert len(ev_edges) == 1 and ev_edges[0]["overlap"] == "5"

    # 4. min_span_count enforcement + idempotent second-pass re-run
    c_bridge = base.sequences["n1"] + "AAAA" + base.sequences["n2"] + "TTTT" + base.sequences["n3"]
    aug_min2 = augment_cfa(base, {"c1": c_bridge}, backend="kmer_containment", params={"k": 15}, min_span_count=2)
    assert not [e for e in aug_min2.edges if e.get("origin") == "bridged"]
    aug_pass1 = augment_cfa(base, {"c1": c_bridge}, backend="kmer_containment", params={"k": 15}, min_span_count=1)
    aug_pass2 = augment_cfa(aug_pass1, {"c1": c_bridge}, backend="kmer_containment", params={"k": 15}, min_span_count=1)
    validate_cfa(aug_pass2)
    assert len(aug_pass2.nodes) == len(aug_pass1.nodes)
    assert len(aug_pass2.edges) == len(aug_pass1.edges)
    assert aug_pass2.metadata["source"]["added_nodes"] == 0
    assert aug_pass2.metadata["source"]["added_edges"] == 0


def test_assembly_source_exclusive_partition_dot_cdbg_mixed_unitig_and_dual_outputs(tmp_path: Path) -> None:
    """#204 B1-B4 & #333 B2: confirmed edge -> both, DOT reads color_set, mixed CDBG unitig, dual outputs."""
    s1 = "ACGTTAGCGATGCTAGGCAATCGTACGTTG"
    s2 = "TTGGCAAATCCGATGGCCTTAGGCAATCCG"
    s3 = "GCTAGGAATCCGTTAGCGAATGGCTAGCAT"
    s4 = "CCAGTCATGCGATTCGAGCTAACGTCAGTC"
    base = CfaGraph(
        metadata={"schema_version": "1.0", "graph_id": "ont_4n", "graph_type": "repeat_graph", "k": 15, "features": {"node": {}, "edge": {"orientation": "str", "overlap": "int"}}},
        sequences={"n1": s1, "n2": s2, "n3": s3, "n4": s4},
        nodes=[{"node_id": "n1"}, {"node_id": "n2"}, {"node_id": "n3"}, {"node_id": "n4"}],
        edges=[
            {"edge_id": "e1", "source": "n1", "target": "n2", "orientation": "++", "overlap": "0"},
            {"edge_id": "e2", "source": "n3", "target": "n4", "orientation": "++", "overlap": "0"},
        ],
        node_header=["node_id"],
        edge_header=["edge_id", "source", "target", "orientation", "overlap"],
    )
    extra = "CCCCCCCCCCGGGGGGGGGGATATATATATCCCCCCCCCCGGGGGGGGGGATATATATAT"
    ev = {"c1": s1 + "AAAA" + s2 + "TTTT" + s3 + extra}

    res = colour_and_augment_by_assembly(
        base,
        ev,
        backend="kmer_containment",
        params={"k": 15},
        min_unaligned=50,
        output_dir=tmp_path / "out_sep",
        output_mode="separate",
    )
    assert (tmp_path / "out_sep" / "coloured_cfa" / "metadata.yaml").is_file()
    assert (tmp_path / "out_sep" / "augmented_cfa" / "metadata.yaml").is_file()

    # Round-trip through dump_cfa/load_cfa to verify color_set persistence
    loaded_col = load_cfa(tmp_path / "out_sep" / "coloured_cfa")
    loaded_aug = load_cfa(tmp_path / "out_sep" / "augmented_cfa")
    validate_cfa(loaded_col)
    validate_cfa(loaded_aug)
    assert_no_target_leak(loaded_col)
    assert_no_target_leak(loaded_aug)

    # Non-augmented coloured graph NEVER has "illumina"; confirmed edge e1 gets "both", unconfirmed e2 gets "ont"
    col_node_src = _node_ns_values(loaded_col, "assembly_source")
    col_edge_src = _edge_ns_values(loaded_col, "assembly_source")
    assert all(len(v) == 1 and v <= {"ont", "both"} for v in col_node_src.values())
    assert all(len(v) == 1 and v <= {"ont", "both"} for v in col_edge_src.values())
    assert col_edge_src["e1"] == {"both"}
    assert col_edge_src["e2"] == {"ont"}

    # Augmented graph partitions all nodes & edges exclusively into ont/illumina/both; bridged edge is illumina (NOT both)
    aug_node_src = _node_ns_values(loaded_aug, "assembly_source")
    aug_edge_src = _edge_ns_values(loaded_aug, "assembly_source")
    assert all(len(v) == 1 and v <= {"ont", "illumina", "both"} for v in aug_node_src.values())
    assert all(len(v) == 1 and v <= {"ont", "illumina", "both"} for v in aug_edge_src.values())
    assert aug_node_src["n1"] == {"both"} and aug_node_src["n4"] == {"ont"}
    ev_nid = next(nid for nid in aug_node_src if nid.startswith("ev_"))
    assert aug_node_src[ev_nid] == {"illumina"}
    assert aug_edge_src["e1"] == {"both"}
    assert aug_edge_src["e2"] == {"ont"}
    bridge_eid = next(e["edge_id"] for e in loaded_aug.edges if e.get("origin") == "bridged")
    assert aug_edge_src[bridge_eid] == {"illumina"}

    # DOT reads assembly_source from color_set (NOT origin)
    dot = render_cross_assembly_dot(loaded_aug)
    assert '"n4" [label="n4\\nont (0.00)"' in dot
    assert '"n1" -> "n2" [label="both", color="#54A24B", style=bold];' in dot
    assert '"n3" -> "n4" [label="ont", color="#4C78A8", style=solid];' in dot
    assert '"n2" -> "n3" [label="illumina", color="#F58518", style=dashed];' in dot

    # CDBG compaction produces mixed unitig (n3=both + n4=ont) and filter_colours works on CDBG + CGT
    cdbg = cfa_to_cdbg(loaded_aug)
    cdbg_as = filter_colours(cdbg, namespaces=["assembly_source"])
    assert {c["namespace"] for c in cdbg_as.colors} == {"assembly_source"}
    cid_to_val = {int(c["color_id"]): str(c["value"]) for c in cdbg_as.colors}
    mixed_units = [u for u in cdbg_as.unitigs if "n3" in u.members and "n4" in u.members]
    assert len(mixed_units) == 1
    assert {cid_to_val[c] for c in mixed_units[0].color_ids} == {"both", "ont"}
    cgt = cdbg_to_cgt(cdbg_as)
    assert cgt.num_nodes == len(cdbg_as.unitigs)


def test_evidence_assembly_colouring_registry_cli_and_hybrid_readiness(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """#317 B5 & #297 B2/B3: registry order, CLI/ClassifierInputs propagation, hybrid readiness & ground_truth."""
    names = registered_names()
    assert "evidence_assembly" in names
    assert names.index("evidence_assembly") < names.index("decaying")

    base = _toy_base_cfa()
    ev_item = next(c for c in applicable(base, BuildContext()) if c.name == "evidence_assembly")
    assert ev_item.available(base, BuildContext()) is False
    ev_fa = tmp_path / "ev.fa"
    ev_fa.write_text(f">c1\n{base.sequences['n1']}\n", encoding="utf-8")
    ev_paf = tmp_path / "ev.paf"
    ev_paf.write_text("c1\t30\t0\t30\t+\tn1\t30\t0\t30\t30\t30\t60\ttp:A:P\n", encoding="utf-8")
    cls = ClassifierInputs(evidence_fasta=ev_fa, evidence_paf=ev_paf)
    cls.check()
    ctx = cls.context(None)
    assert ctx.evidence_fasta == ev_fa and ctx.evidence_paf == ev_paf
    assert ev_item.available(base, ctx) is True

    # #297 B2: readiness check for phage_species_5_hybrid must require samovar, flye, megahit, megahit_toolkit, minimap2
    monkeypatch.setattr(shutil, "which", lambda _name: None)
    missing = check_ready("phage_species_5_hybrid")
    joined = " ".join(missing)
    for prog in ("samovar", "flye", "megahit", "megahit_toolkit", "minimap2"):
        assert prog in joined, f"Expected {prog} in readiness errors: {missing}"

    # #297 B3: write_hybrid_ground_truth maps both nodes and contigs to genomes
    truth_genome = base.sequences["n1"] + "AAAA" + base.sequences["n2"] + "TTTT" + base.sequences["n3"]
    node_tsv, contig_tsv = write_hybrid_ground_truth(base, {"ill_1": truth_genome}, {"phage_1": truth_genome}, tmp_path / "gt")
    assert node_tsv.is_file() and contig_tsv.is_file()
    node_lines = node_tsv.read_text(encoding="utf-8").splitlines()
    assert len(node_lines) == 4 and all("phage_1" in line for line in node_lines[1:])
    contig_lines = contig_tsv.read_text(encoding="utf-8").splitlines()
    assert len(contig_lines) == 2 and "phage_1" in contig_lines[1]


def test_score_cross_assembly_noisy_ont_chimeric_bridges_and_full_metrics() -> None:
    """#205 B3/B4: scorer handles ~5% ONT error, detects chimeric bridges, and computes all required metrics."""
    s1 = "ACGTTAGCGATGCTAGGCAATCGTACGTTGCTAAGTCGATCCGATGCTAGGCAATCGTAC"
    s2 = "TTGGCAAATCCGATGGCCTTAGGCAATCCGAACTTGCTAGGATCCGAATCCGATGGCCTT"
    s3 = "GCTAGGAATCCGTTAGCGAATGGCTAGCATGTCAGTCGATCCTAGGAATCCGTTAGCGAA"
    g2 = "CCAGTCATGCGATTCGAGCTAACGTCAGTCGATCGAATCGTAGCTGATCGATGCTAGCTA"
    extra = "ACACACACACGTGTGTGTGTACACACACACGTGTGTGTGTACACACACACGTGTGTGTGT"
    truth_g1 = s1 + "AAAA" + s2 + "TTTT" + s3 + extra
    truth_g2 = g2 + "CCCC" + "TAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGC"

    def _mut5(seq: str) -> str:
        flip = {"A": "C", "C": "G", "G": "T", "T": "A"}
        arr = list(seq)
        for i in range(10, len(arr), 20):
            arr[i] = flip.get(arr[i], "A")
        return "".join(arr)

    ont_base = CfaGraph(
        metadata={"schema_version": "1.0", "graph_id": "ont_noisy", "graph_type": "repeat_graph", "k": 15, "features": {"node": {}, "edge": {"orientation": "str", "overlap": "int"}}},
        sequences={"n1": _mut5(s1), "n2": _mut5(s2), "n3": _mut5(s3), "n4": _mut5(g2)},
        nodes=[{"node_id": "n1"}, {"node_id": "n2"}, {"node_id": "n3"}, {"node_id": "n4"}],
        edges=[{"edge_id": "e1", "source": "n1", "target": "n2", "orientation": "++", "overlap": "0"}],
        node_header=["node_id"],
        edge_header=["edge_id", "source", "target", "orientation", "overlap"],
    )
    good_aln = AlignmentTable(
        records=(
            AlignmentRecord("c1", len(truth_g1), 0, 60, "n1", 60, 0, 60, "+", 0.95, 60, True),
            AlignmentRecord("c1", len(truth_g1), 64, 124, "n2", 60, 0, 60, "+", 0.95, 60, True),
            AlignmentRecord("c1", len(truth_g1), 128, 188, "n3", 60, 0, 60, "+", 0.95, 60, True),
        )
    )
    aug_ok = paint_assembly_source(augment_cfa(ont_base, {"c1": truth_g1}, alignment=good_aln, min_unaligned=50))
    m_ok = score_cross_assembly(ont_base, aug_ok, truth_genomes={"phage_1": truth_g1, "phage_2": truth_g2})
    assert m_ok.base_genome_cov_frac > 0.5
    assert m_ok.coverage_gain > 0.0
    assert m_ok.total_bridges == 1 and m_ok.correct_bridges == 1 and m_ok.chimeric_bridges == 0
    assert m_ok.bridge_precision == pytest.approx(1.0)
    assert m_ok.confirmed_edges_total == 1 and m_ok.confirmed_edge_precision == pytest.approx(1.0)
    assert m_ok.evidence_group_precision == pytest.approx(1.0)
    assert m_ok.evidence_group_recall == pytest.approx(1.0)
    assert m_ok.support_bin_accuracy["high"] == pytest.approx(1.0)
    assert m_ok.identity_error_mae < 0.05

    chim_aln = AlignmentTable(
        records=(
            AlignmentRecord("c_chim", 120, 0, 60, "n3", 60, 0, 60, "+", 0.95, 60, True),
            AlignmentRecord("c_chim", 120, 60, 120, "n4", 60, 0, 60, "+", 0.95, 60, True),
        )
    )
    aug_chim = paint_assembly_source(augment_cfa(ont_base, {"c_chim": s3 + g2}, alignment=chim_aln, min_unaligned=200))
    m_chim = score_cross_assembly(ont_base, aug_chim, truth_genomes={"phage_1": truth_g1, "phage_2": truth_g2})
    assert m_chim.total_bridges == 1
    assert m_chim.correct_bridges == 0
    assert m_chim.chimeric_bridges == 1
    assert m_chim.bridge_precision == pytest.approx(0.0)
    assert m_chim.chimeric_rate == pytest.approx(1.0)
    assert m_chim.chimeric_rate_by_span_threshold[1] == pytest.approx(1.0)
    assert m_chim.evidence_group_precision == pytest.approx(0.0)

    with pytest.raises(ContractError, match="non-empty truth_genomes"):
        score_cross_assembly(ont_base, aug_ok, truth_genomes={})


def test_phage_species_5_hybrid_contract_only_deterministic(tmp_path: Path) -> None:
    """#297: phage_species_5_hybrid contract-only output is deterministic and dual-technology."""
    from metametro.bench.data.universal.catalog import external_specs, write_external_contract

    spec = external_specs()["phage_species_5_hybrid"]
    assert spec.assembler == "metaflye+megahit"
    assert [lib.technology for lib in spec.libraries] == ["ont", "illumina"]
    d1, d2 = tmp_path / "r1", tmp_path / "r2"
    write_external_contract(spec, d1)
    write_external_contract(spec, d2)
    f1 = sorted(p.relative_to(d1).as_posix() for p in d1.rglob("*") if p.is_file())
    f2 = sorted(p.relative_to(d2).as_posix() for p in d2.rglob("*") if p.is_file())
    assert f1 and f1 == f2
    for rel in f1:
        assert (d1 / rel).read_bytes() == (d2 / rel).read_bytes()


def test_cross_assembly_example_artifacts_exist() -> None:
    """#204 B3: runnable example script and rendered DOT/SVG artifacts exist."""
    root = Path(__file__).resolve().parents[1]
    assert (root / "examples" / "cross_assembly" / "run.py").is_file()
    assert (root / "examples" / "cross_assembly" / "data" / "cross_assembly.dot").is_file()
    assert (root / "examples" / "cross_assembly" / "data" / "cross_assembly.svg").is_file()


@pytest.mark.optional
def test_minimap2_backend_smoke(tmp_path: Path) -> None:
    """#307/#1385 optional test: real minimap2 alignment when minimap2 is installed on PATH."""
    if shutil.which("minimap2") is None:
        pytest.skip("minimap2 not installed")
    # Sequences >=200 bp so minimap2's default chain length produces real hits (#1385).
    motif = "ACGTTAGCGATGCTAGGCAATCGTACGTTGCTAAGTCGATCCGTAGCGAT"
    s1 = motif * 4
    s2 = ("CCAGTCATGCGATTCGAGCTAACGTCAGTCGATCGAATCGTAGCTGATCG") * 4
    base = CfaGraph(
        metadata={
            "schema_version": "1.0",
            "graph_id": "mm2_smoke",
            "graph_type": "debruijn",
            "k": 21,
            "features": {"node": {}, "edge": {"orientation": "str", "overlap": "int"}},
        },
        sequences={"n1": s1, "n2": s2},
        nodes=[{"node_id": "n1"}, {"node_id": "n2"}],
        edges=[{"edge_id": "e1", "source": "n1", "target": "n2", "orientation": "++", "overlap": "0"}],
        node_header=["node_id"],
        edge_header=["edge_id", "source", "target", "orientation", "overlap"],
    )
    ev = {"c1": s1 + s2}
    table = align_evidence(base, ev, backend="minimap2", work_dir=tmp_path)
    assert table.metadata["method"] == "minimap2"
    assert len(table.records) >= 1


# --- R3 (#297, #205) ---

_GFA_REPEAT = "H\tVN:Z:1.0\nS\tedge_1\t{s1}\nS\tedge_2\t{s2}\nL\tedge_1\t+\tedge_2\t+\t0M\n"
_GFA_FINAL = "H\tVN:Z:1.0\nS\tedge_9\t{s3}\n"


class _FakeCompleted:
    def __init__(self, returncode: int = 0, stdout: str = "", stderr: str = "") -> None:
        self.returncode = returncode
        self.stdout = stdout
        self.stderr = stderr


def _install_fake_hybrid_tools(monkeypatch: pytest.MonkeyPatch, calls: list[list[str]], *, flye_repeat: bool = True) -> None:
    """Replace samovar/flye/megahit/megahit_toolkit/minimap2 with deterministic fakes."""
    import subprocess as sp

    from metametro.bench import hybrid

    monkeypatch.setattr(hybrid.shutil, "which", lambda name: f"/fake/bin/{name}")
    seqs = _toy_base_cfa().sequences
    # Second MEGAHIT contig continues the first with the assembly overlap of k=21.
    _linked = seqs["n1"][-21:] + "GGCCAATTGCA"

    def fake_run(argv, check=False, cwd=None, capture_output=False, text=False):
        argv = [str(a) for a in argv]
        calls.append(argv)
        prog = Path(argv[0]).name
        if prog == "samovar":
            out = Path(argv[argv.index("--output_dir") + 1])
            gen = argv[argv.index("--reads_generator") + 1]
            (out / ".generate").mkdir(parents=True, exist_ok=True)
            (out / ".generate" / "generate.sh").write_text(f"#!/bin/bash\n# fake {gen}\n", encoding="utf-8")
            return _FakeCompleted()
        if prog == "bash":
            out = Path(cwd)
            gen = (out / ".generate" / "generate.sh").read_text(encoding="utf-8").split()[-1]
            initial = out / "initial"
            initial.mkdir(parents=True, exist_ok=True)
            (initial / "1_full_R1.fastq").write_text("@r\nACGT\n+\nIIII\n", encoding="utf-8")
            if gen == "iss":
                (initial / "1_full_R2.fastq").write_text("@r\nACGT\n+\nIIII\n", encoding="utf-8")
            else:
                (initial / "1_full_R2.fastq").write_text("", encoding="utf-8")
            # A stray FASTQ in the root must not be picked up instead of initial/.
            (out / "stray_R1.fastq").write_text("", encoding="utf-8")
            return _FakeCompleted()
        if prog == "flye":
            out = Path(argv[argv.index("--out-dir") + 1])
            assert Path(argv[2]).parent.name == "initial"
            out.mkdir(parents=True, exist_ok=True)
            (out / "assembly_graph.gfa").write_text(_GFA_FINAL.format(s3=seqs["n3"]), encoding="utf-8")
            if flye_repeat:
                (out / "20-repeat").mkdir(exist_ok=True)
                (out / "20-repeat" / "graph_before_rr.gfa").write_text(
                    _GFA_REPEAT.format(s1=seqs["n1"], s2=seqs["n2"]), encoding="utf-8"
                )
            return _FakeCompleted()
        if prog == "megahit":
            out = Path(argv[argv.index("-o") + 1])
            assert Path(argv[argv.index("-1") + 1]).parent.name == "initial"
            assert Path(argv[argv.index("-2") + 1]).name == "1_full_R2.fastq"
            out.mkdir(parents=True, exist_ok=True)
            (out / "final.contigs.fa").write_text(
                f">k21_1 flag=1 multi=2.0 len={len(seqs['n1'])}\n{seqs['n1']}\n"
                f">k21_2 flag=1 multi=2.0 len={len(_linked)}\n{_linked}\n",
                encoding="utf-8",
            )
            return _FakeCompleted()
        if prog == "megahit_toolkit":
            assert argv[1] == "contig2fastg" and argv[2] == "21"
            return _FakeCompleted(
                stdout=(
                    f">NODE_1_length_{len(seqs['n1'])}_cov_2.0_ID_1:NODE_2_length_{len(_linked)}_cov_2.0_ID_2;\n{seqs['n1']}\n"
                    f">NODE_2_length_{len(_linked)}_cov_2.0_ID_2;\n{_linked}\n"
                )
            )
        raise AssertionError(f"unexpected command {argv}")

    monkeypatch.setattr(sp, "run", fake_run)


def _hybrid_genomes(tmp_path: Path) -> Path:
    gdir = tmp_path / "genomes"
    gdir.mkdir()
    seqs = {
        "T1": "ACGTTAGCGATGCTAGGCAATCGTACGTTGCTAAGTCGATCCGATGCTAGGCAATCGTAC",
        "T3": "CCAGTCATGCGATTCGAGCTAACGTCAGTCGATCGAATCGTAGCTGATCGATGCTAGCTA",
        "T4": "TTGCATGCTAGCTAGCGATCGATGCTAGCTAGCATCGATCGTAGCTAGCGATCGATGCTA",
        "T5": "GGCATCGATCGTAGCTAGCTAGCGATCGATGCTAGCTAGCATCGATCGTAGCTAGCGATC",
        "T7": "AAGCTAGCTAGCGATCGATGCTAGCTAGCATCGATCGTAGCTAGCGATCGATGCTAGCTA",
    }
    for name, seq in seqs.items():
        (gdir / f"{name}.fna").write_text(f">{name}\n{seq}\n", encoding="utf-8")
    return gdir


def test_hybrid_builder_samovar_flags_generate_script_flye_repeat_graph_and_fastg(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """#297 R2 B1-B4: Samovar flags, generate.sh execution, initial/ FASTQ, 20-repeat GFA, contig2fastg evidence graph."""
    from metametro.bench.hybrid import run_phage_hybrid_assemblies

    calls: list[list[str]] = []
    _install_fake_hybrid_tools(monkeypatch, calls)
    gdir = _hybrid_genomes(tmp_path)
    work = tmp_path / "work"
    base, contigs, truth, evidence_graph = run_phage_hybrid_assemblies(
        genomes_dir=gdir, work_dir=work, total_reads=4000, k=21
    )

    # B1: exact Samovar flags
    samovar_calls = [c for c in calls if Path(c[0]).name == "samovar"]
    assert len(samovar_calls) == 2
    ont_call, ill_call = samovar_calls
    for call, reads_dir in ((ont_call, work / "ont" / "reads"), (ill_call, work / "illumina" / "reads")):
        assert call[1] == "generate"
        assert call[call.index("--genome_dir") + 1]
        assert Path(call[call.index("--output_dir") + 1]) == reads_dir
        assert call[call.index("--total_reads") + 1] == "4000"
        for bad in ("--output", "--technology", "--genomes", "--total-reads"):
            assert bad not in call
    assert ont_call[ont_call.index("--reads_generator") + 1] == "ont"
    assert ill_call[ill_call.index("--reads_generator") + 1] == "iss"
    assert Path(ill_call[ill_call.index("--genome_dir") + 1]) == gdir
    # ONT genomes are staged with pinned taxid headers (CAMISIM needs a numeric taxid)
    staged = Path(ont_call[ont_call.index("--genome_dir") + 1])
    assert staged == work / "ont" / "genomes"
    assert "taxid:2492962" in (staged / "T1.fna").read_text(encoding="utf-8").splitlines()[0]
    assert (gdir / "T1.fna").read_text(encoding="utf-8").splitlines()[0] == ">T1"

    # B2: generate.sh executed for both libraries, FASTQ discovered in initial/
    bash_calls = [c for c in calls if c[0] == "bash"]
    assert sorted(Path(c[1]) for c in bash_calls) == sorted(
        [work / "ont" / "reads" / ".generate" / "generate.sh", work / "illumina" / "reads" / ".generate" / "generate.sh"]
    )
    flye_calls = [c for c in calls if Path(c[0]).name == "flye"]
    assert len(flye_calls) == 1
    assert Path(flye_calls[0][2]) == work / "ont" / "reads" / "initial" / "1_full_R1.fastq"

    # B3: 20-repeat/graph_before_rr.gfa preferred over assembly_graph.gfa
    assert set(base.sequences) == {"edge_1", "edge_2"}
    assert len(base.edges) == 1

    # B4: contig2fastg on final.contigs.fa with k parsed from >k21_ header, loaded as evidence graph
    toolkit_calls = [c for c in calls if Path(c[0]).name == "megahit_toolkit"]
    assert toolkit_calls == [["/fake/bin/megahit_toolkit", "contig2fastg", "21", str(contigs)]]
    assert (contigs.parent / "final.contigs.fastg").is_file()
    assert evidence_graph.metadata["graph_id"] == "phage_species_5_hybrid_megahit"
    assert len(evidence_graph.nodes) == 2 and len(evidence_graph.edges) == 1
    assert set(truth) == {"T1", "T3", "T4", "T5", "T7"}


def test_hybrid_builder_falls_back_to_final_flye_graph(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """#297 R2 B3: without 20-repeat/graph_before_rr.gfa the final assembly_graph.gfa is used."""
    from metametro.bench.hybrid import run_phage_hybrid_assemblies

    calls: list[list[str]] = []
    _install_fake_hybrid_tools(monkeypatch, calls, flye_repeat=False)
    base, _c, _t, _g = run_phage_hybrid_assemblies(
        genomes_dir=_hybrid_genomes(tmp_path), work_dir=tmp_path / "work", total_reads=100
    )
    assert set(base.sequences) == {"edge_9"}


def test_hybrid_benchbuild_passes_evidence_graph(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """#297 R2 B4: benchbuild forwards the MEGAHIT evidence_graph into colour_and_augment_by_assembly."""
    import metametro.contracts.cross_assembly as cx
    import importlib

    build_module = importlib.import_module("metametro.bench.build")

    src = Path(build_module.__file__).read_text(encoding="utf-8")
    hybrid_block = src[src.index('if spec.name == "phage_species_5_hybrid":\n        from metametro.bench.hybrid') :]
    hybrid_block = hybrid_block[: hybrid_block.index("if spec.name.startswith(\"phage_species_5\"):")]
    assert "evidence_graph=evidence_graph" in hybrid_block
    assert "base_cfa, evidence_fa, truth_genomes, evidence_graph = run_phage_hybrid_assemblies(" in hybrid_block
    assert hasattr(cx, "colour_and_augment_by_assembly")


def test_cross_assembly_metrics_script_reproduces_committed_tsv(tmp_path: Path) -> None:
    """#205 R2 B2: scripts/cross_assembly_metrics.py regenerates docs/benchmarks/cross-assembly-metrics.tsv byte for byte."""
    import subprocess
    import sys

    root = Path(__file__).resolve().parents[1]
    out = tmp_path / "metrics.tsv"
    done = subprocess.run(
        [sys.executable, str(root / "scripts" / "cross_assembly_metrics.py"), "--output", str(out)],
        check=False,
        capture_output=True,
        text=True,
        cwd=str(root),
    )
    assert done.returncode == 0, done.stderr
    def _metric_rows(path: Path) -> list[list[str]]:
        lines = [line.split("\t") for line in path.read_text(encoding="utf-8").splitlines()]
        return [row[:-1] + [row[-1].split(";")[0]] for row in lines]
    assert _metric_rows(out) == _metric_rows(root / "docs" / "benchmarks" / "cross-assembly-metrics.tsv")
    again = tmp_path / "again.tsv"
    subprocess.run(
        [sys.executable, str(root / "scripts" / "cross_assembly_metrics.py"), "--output", str(again)],
        check=True,
        cwd=str(root),
    )
    assert again.read_bytes() == out.read_bytes()
    rows = out.read_text(encoding="utf-8").splitlines()
    assert rows[1].startswith("ont_5pct_baseline\tbaseline_ont_only\t")
    assert rows[2].startswith("ont_5pct_plus_illumina\taugmented_ont_illumina\t")


def test_support_bin_accuracy_requires_matching_supporting_contig_genome() -> None:
    """#205 R2 note: support_bin_accuracy checks the node genome against the supporting contig genome."""
    s1 = "ACGTTAGCGATGCTAGGCAATCGTACGTTGCTAAGTCGATCCGATGCTAGGCAATCGTAC"
    g2 = "CCAGTCATGCGATTCGAGCTAACGTCAGTCGATCGAATCGTAGCTGATCGATGCTAGCTA"
    base = CfaGraph(
        metadata={"schema_version": "1.0", "graph_id": "ont_support", "graph_type": "repeat_graph", "k": 15, "features": {"node": {}, "edge": {"orientation": "str", "overlap": "int"}}},
        sequences={"n1": s1},
        nodes=[{"node_id": "n1"}],
        edges=[],
        node_header=["node_id"],
        edge_header=["edge_id", "source", "target", "orientation", "overlap"],
    )
    coloured = colour_and_augment_by_assembly(
        base, {"c_same": s1}, backend="kmer_containment", params={"k": 15}
    ).coloured
    truth = {"g1": s1 + "ACGTACGTAC", "g2": g2}
    same = score_cross_assembly(base, coloured, truth_genomes=truth, evidence_sequences={"c_same": s1})
    assert same.support_bin_accuracy["high"] == pytest.approx(1.0)
    # Same node, but the supporting contig id now names a contig from the other genome.
    import copy

    recoloured = copy.deepcopy(coloured)
    for row in recoloured.nodes:
        if str(row["node_id"]) == "n1":
            assert row["evidence_contigs"] == "c_same"
            row["evidence_contigs"] = "c_other"
    mismatch = score_cross_assembly(base, recoloured, truth_genomes=truth, evidence_sequences={"c_other": g2})
    bins = mismatch.support_bin_accuracy
    assert bins, bins
    assert "high" in bins and bins["high"] == pytest.approx(0.0)
