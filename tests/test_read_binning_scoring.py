"""Mandatory tests for Kraken 2 taxonomic read-binning scoring (#1362, S5.4)."""

from __future__ import annotations

from pathlib import Path

import pytest

from metametro.bench.kraken_pin import pinned_taxdump
from metametro.bench.scoring.read_binning import (
    ReadBinningScore,
    classify_read_call,
    load_taxdump_nodes,
    parse_kraken2_read_calls,
    score_kraken2_output,
    score_read_binning,
)
from metametro.errors import ContractError
from metametro.tables import write_tsv

pytestmark = pytest.mark.mandatory


def _toy_taxonomy() -> tuple[dict[int, int], dict[int, str]]:
    # 1 (root) -> 2 (domain) -> 10 (family) -> 100 (genus) -> 1000 (species) -> 10001 (strain)
    #                                                      -> 1001 (species)
    #                                       -> 200 (genus) -> 2000 (species)
    #                        -> 20 (family) -> 300 (genus) -> 3000 (species)
    parents = {
        1: 1,
        2: 1,
        10: 2,
        20: 2,
        100: 10,
        200: 10,
        300: 20,
        1000: 100,
        1001: 100,
        10001: 1000,
        2000: 200,
        3000: 300,
    }
    ranks = {
        1: "no rank",
        2: "domain",
        10: "family",
        20: "family",
        100: "genus",
        200: "genus",
        300: "genus",
        1000: "species",
        1001: "species",
        10001: "no rank",
        2000: "species",
        3000: "species",
    }
    return parents, ranks


def test_classify_read_call_all_four_outcomes_at_species() -> None:
    parents, ranks = _toy_taxonomy()
    # Exact species match -> correct
    assert classify_read_call(1000, 1000, parents, ranks, rank="species") == "correct"
    # Descendant (strain below species) -> correct
    assert classify_read_call(10001, 1000, parents, ranks, rank="species") == "correct"
    # Truth is strain, prediction is species -> correct
    assert classify_read_call(1000, 10001, parents, ranks, rank="species") == "correct"
    # Genus, family, domain, root -> vague_ancestor
    for ancestor in (100, 10, 2, 1):
        assert classify_read_call(ancestor, 10001, parents, ranks, rank="species") == "vague_ancestor"
    # Sibling species, cousin genus/species, other family, unknown taxid -> incorrect
    for wrong in (1001, 200, 2000, 3000, 999999):
        assert classify_read_call(wrong, 1000, parents, ranks, rank="species") == "incorrect"
    # 0, negative, None -> unclassified
    for unclass in (0, -1, None):
        assert classify_read_call(unclass, 1000, parents, ranks, rank="species") == "unclassified"


def test_classify_read_call_changes_across_ranks() -> None:
    parents, ranks = _toy_taxonomy()
    # Call at genus 100 for truth species 1000: vague_ancestor at species, correct at genus & family
    assert classify_read_call(100, 1000, parents, ranks, rank="species") == "vague_ancestor"
    assert classify_read_call(100, 1000, parents, ranks, rank="genus") == "correct"
    assert classify_read_call(100, 1000, parents, ranks, rank="family") == "correct"
    # Call at sibling species 1001 for truth 1000: incorrect at species, correct at genus & family
    assert classify_read_call(1001, 1000, parents, ranks, rank="species") == "incorrect"
    assert classify_read_call(1001, 1000, parents, ranks, rank="genus") == "correct"
    assert classify_read_call(1001, 1000, parents, ranks, rank="family") == "correct"
    # Call at family 10 for truth 1000: vague_ancestor at genus, correct at family
    assert classify_read_call(10, 1000, parents, ranks, rank="genus") == "vague_ancestor"
    assert classify_read_call(10, 1000, parents, ranks, rank="family") == "correct"


def test_score_read_binning_exact_kraken2_formulas() -> None:
    parents, ranks = _toy_taxonomy()
    truth = {
        "r1": 10001,  # correct (exact species 1000)
        "r2": 1000,   # correct (descendant strain 10001)
        "r3": 1000,   # correct (exact 1000)
        "r4": 1000,   # incorrect (sibling 1001)
        "r5": 1000,   # vague_ancestor (genus 100)
        "r6": 1000,   # vague_ancestor (root 1)
        "r7": 1000,   # unclassified (0)
        "r8": 1000,   # unclassified (missing from predictions)
    }
    preds = {
        "r1": 1000,
        "r2": 10001,
        "r3": 1000,
        "r4": 1001,
        "r5": 100,
        "r6": 1,
        "r7": 0,
    }
    score = score_read_binning(
        preds, truth, parents, ranks, rank="species", truth_source="synthetic_truth", ambiguous_skipped=2
    )
    assert isinstance(score, ReadBinningScore)
    assert score.rank == "species"
    assert score.truth_source == "synthetic_truth"
    assert score.total == 8
    assert (score.correct, score.incorrect, score.unclassified, score.vague_ancestor) == (3, 1, 2, 2)
    assert (score.tp, score.fp, score.fn, score.vp) == (3, 1, 2, 2)
    assert score.ambiguous_skipped == 2
    # sensitivity = TP / total = 3 / 8 = 0.375
    assert score.sensitivity == pytest.approx(3 / 8)
    # ppv = TP / (TP + FP) = 3 / (3 + 1) = 0.75 (vague_ancestor excluded!)
    assert score.ppv == pytest.approx(3 / 4)
    # f1 = 2 * sens * ppv / (sens + ppv) = 2 * 0.375 * 0.75 / 1.125 = 0.5
    assert score.f1 == pytest.approx(0.5)
    # coverage = (TP + FP + VP) / total = 6 / 8 = 0.75
    assert score.coverage == pytest.approx(6 / 8)
    d = score.to_dict()
    assert d["tp"] == 3 and d["fp"] == 1 and d["fn"] == 2 and d["vp"] == 2
    assert d["ppv"] == pytest.approx(0.75)
    assert d["sensitivity"] == pytest.approx(0.375)


def test_score_read_binning_zero_and_all_vague_edge_cases() -> None:
    parents, ranks = _toy_taxonomy()
    empty = score_read_binning({}, {}, parents, ranks, rank="species")
    assert empty.total == 0
    assert (empty.sensitivity, empty.ppv, empty.f1, empty.coverage) == (0.0, 0.0, 0.0, 0.0)

    # All calls are vague ancestors -> TP=0, FP=0 -> ppv=0, sensitivity=0, f1=0, coverage=1.0
    vague_only = score_read_binning({"r1": 100}, {"r1": 1000}, parents, ranks, rank="species")
    assert vague_only.vp == 1
    assert vague_only.sensitivity == 0.0
    assert vague_only.ppv == 0.0
    assert vague_only.f1 == 0.0
    assert vague_only.coverage == 1.0


def test_paired_mates_count_as_one_fragment_and_conflicts_fail() -> None:
    parents, ranks = _toy_taxonomy()
    truth = {"frag1/1": 1000, "frag1/2": 1000, "frag2/1": 2000, "frag2/2": 2000}
    preds = {"frag1/1": 1000, "frag1/2": 1000, "frag2": 100}
    score = score_read_binning(preds, truth, parents, ranks, rank="species")
    assert score.total == 2
    assert score.correct == 1
    assert score.incorrect == 1

    # Conflicting mate predictions raise ContractError
    with pytest.raises(ContractError):
        score_read_binning({"frag1/1": 1000, "frag1/2": 1001}, {"frag1": 1000}, parents, ranks)

    # Conflicting mate truth raises ContractError
    with pytest.raises(ContractError):
        score_read_binning({"frag1": 1000}, {"frag1/1": 1000, "frag1/2": 2000}, parents, ranks)


def test_parse_kraken2_read_calls_and_errors(tmp_path: Path) -> None:
    k2 = tmp_path / "reads.kraken2"
    k2.write_text(
        "C\tread_a/1\t1000\t150\t1000:50\n"
        "C\tread_a/2\t1000\t150\t1000:45\n"
        "U\tread_b\t0\t150\t0:116\n",
        encoding="utf-8",
    )
    calls = parse_kraken2_read_calls(k2)
    assert calls == {"read_a": 1000, "read_b": 0}

    # Conflicting mate calls in Kraken 2 output
    bad_mates = tmp_path / "conflict.kraken2"
    bad_mates.write_text(
        "C\tread_a/1\t1000\t150\t1000:50\n"
        "C\tread_a/2\t1001\t150\t1001:45\n",
        encoding="utf-8",
    )
    with pytest.raises(ContractError):
        parse_kraken2_read_calls(bad_mates)

    # Bad status column
    bad_status = tmp_path / "bad_status.kraken2"
    bad_status.write_text("X\tread_a\t1000\t150\t1000:50\n", encoding="utf-8")
    with pytest.raises(ContractError):
        parse_kraken2_read_calls(bad_status)


def test_invalid_rank_and_missing_true_rank_raise() -> None:
    parents, ranks = _toy_taxonomy()
    with pytest.raises(ContractError):
        classify_read_call(1000, 1000, parents, ranks, rank="strain")
    # Genus 100 has no species ancestor
    with pytest.raises(ContractError):
        classify_read_call(100, 100, parents, ranks, rank="species")


def test_load_taxdump_nodes_reads_pinned_phage_taxdump() -> None:
    taxdump = pinned_taxdump("phage_species_5_x10")
    assert taxdump is not None
    parents, ranks = load_taxdump_nodes(taxdump / "nodes.dmp")
    assert ranks[10665] == "species"
    assert parents[10665] == 10663
    assert ranks[10663] == "genus"
    assert parents[2681598] == 10665


def test_score_kraken2_output_end_to_end_with_pinned_phage_taxdump(tmp_path: Path) -> None:
    taxdump = pinned_taxdump("phage_species_5_x10")
    assert taxdump is not None
    truth_path = tmp_path / "read_to_genome.tsv"
    write_tsv(
        truth_path,
        ["read_id", "sample_id", "genome_id", "ambiguous"],
        [
            {"read_id": "frag1/1", "sample_id": "s1", "genome_id": "T4", "ambiguous": "no"},
            {"read_id": "frag1/2", "sample_id": "s1", "genome_id": "T4", "ambiguous": "no"},
            {"read_id": "frag2", "sample_id": "s1", "genome_id": "T4", "ambiguous": "no"},
            {"read_id": "frag3", "sample_id": "s1", "genome_id": "T4", "ambiguous": "no"},
            {"read_id": "frag4", "sample_id": "s1", "genome_id": "T4", "ambiguous": "no"},
            {"read_id": "frag5", "sample_id": "s1", "genome_id": "T5", "ambiguous": "yes"},
        ],
    )
    k2_path = tmp_path / "reads.kraken2"
    k2_path.write_text(
        "C\tfrag1/1\t2681598\t150\t2681598:40\n"  # strain under T4 species 10665 -> correct
        "C\tfrag1/2\t2681598\t150\t2681598:38\n"
        "C\tfrag2\t10663\t150\t10663:30\n"        # genus of T4 -> vague_ancestor at species, correct at genus
        "C\tfrag3\t10726\t150\t10726:30\n"        # T5 species -> incorrect
        "U\tfrag4\t0\t150\t0:116\n"               # unclassified
        "C\tfrag5\t10726\t150\t10726:40\n",       # ambiguous -> skipped
        encoding="utf-8",
    )
    genome_to_taxid = {"T4": 10665, "T5": 10726}

    sp = score_kraken2_output(
        k2_path, truth_path, genome_to_taxid, taxdump / "nodes.dmp", rank="species"
    )
    assert sp.total == 4
    assert sp.ambiguous_skipped == 1
    assert (sp.correct, sp.vague_ancestor, sp.incorrect, sp.unclassified) == (1, 1, 1, 1)
    assert sp.sensitivity == pytest.approx(0.25)
    assert sp.ppv == pytest.approx(0.5)
    assert sp.coverage == pytest.approx(0.75)

    gen = score_kraken2_output(
        k2_path, truth_path, genome_to_taxid, taxdump / "nodes.dmp", rank="genus"
    )
    assert (gen.correct, gen.vague_ancestor, gen.incorrect, gen.unclassified) == (2, 0, 1, 1)
    assert gen.sensitivity == pytest.approx(0.5)
    assert gen.ppv == pytest.approx(2 / 3)


def test_score_kraken2_output_rejects_unknown_genome_and_missing_files(tmp_path: Path) -> None:
    taxdump = pinned_taxdump("phage_species_5_x10")
    assert taxdump is not None
    truth_path = tmp_path / "read_to_genome.tsv"
    write_tsv(
        truth_path,
        ["read_id", "sample_id", "genome_id", "ambiguous"],
        [{"read_id": "r1", "sample_id": "s1", "genome_id": "UNKNOWN", "ambiguous": "no"}],
    )
    k2_path = tmp_path / "reads.kraken2"
    k2_path.write_text("U\tr1\t0\t100\t0:66\n", encoding="utf-8")
    with pytest.raises(ContractError):
        score_kraken2_output(k2_path, truth_path, {"T4": 10665}, taxdump / "nodes.dmp")
    with pytest.raises(ContractError):
        score_kraken2_output(tmp_path / "missing.k2", truth_path, {"UNKNOWN": 10665}, taxdump / "nodes.dmp")
