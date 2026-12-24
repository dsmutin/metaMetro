"""Mandatory tests for profiling truth-source provenance (requested vs realized, #1364, S5.6)."""

from __future__ import annotations

from pathlib import Path

import pytest

from metametro.bench.data.universal import ncbi_pipeline
from metametro.bench.kraken_pin import pinned_taxdump
from metametro.bench.scoring import (
    TRUTH_SOURCES,
    ProfilingTruth,
    compare_requested_vs_realized,
    load_taxdump_nodes,
    realized_truth_from_read_metadata,
    requested_truth_from_counts,
    score_profiling,
)
from metametro.errors import ContractError
from metametro.tables import write_tsv

pytestmark = pytest.mark.mandatory


def test_profiling_truth_validates_source() -> None:
    assert TRUTH_SOURCES == ("requested", "realized")
    req = requested_truth_from_counts({10665: 60, 10726: 40}, rank="species", origin="abundance.csv")
    assert req.source == "requested"
    assert req.rank == "species"
    assert req.origin == "abundance.csv"
    assert req.total_fragments == 100
    assert req.abundances[10665] == pytest.approx(0.6)
    assert req.abundances[10726] == pytest.approx(0.4)

    with pytest.raises(ContractError):
        ProfilingTruth(abundances={1: 1.0}, source="unknown")
    with pytest.raises(ContractError):
        requested_truth_from_counts({1: -5})


def test_realized_truth_from_read_metadata_collapses_mates_and_skips_ambiguous(tmp_path: Path) -> None:
    meta = tmp_path / "read_to_genome.tsv"
    write_tsv(
        meta,
        ["read_id", "sample_id", "genome_id", "ambiguous"],
        [
            {"read_id": "frag1/1", "sample_id": "s1", "genome_id": "T4", "ambiguous": "no"},
            {"read_id": "frag1/2", "sample_id": "s1", "genome_id": "T4", "ambiguous": "no"},
            {"read_id": "frag2", "sample_id": "s1", "genome_id": "T4", "ambiguous": "no"},
            {"read_id": "frag3", "sample_id": "s1", "genome_id": "T5", "ambiguous": "no"},
            {"read_id": "frag4", "sample_id": "s1", "genome_id": "T5", "ambiguous": "yes"},
        ],
    )
    truth = realized_truth_from_read_metadata(meta, {"T4": 10665, "T5": 10726})
    assert truth.source == "realized"
    assert truth.origin == "read_to_genome.tsv"
    assert truth.total_fragments == 3
    assert truth.ambiguous_skipped == 1
    assert truth.abundances[10665] == pytest.approx(2 / 3)
    assert truth.abundances[10726] == pytest.approx(1 / 3)


def test_realized_truth_rolls_up_with_pinned_phage_taxdump(tmp_path: Path) -> None:
    taxdump = pinned_taxdump("phage_species_5_x10")
    assert taxdump is not None
    parents, ranks = load_taxdump_nodes(taxdump / "nodes.dmp")
    meta = tmp_path / "metadata.tsv"
    write_tsv(
        meta,
        ["read_id", "sample_id", "library_id", "technology", "genome_id", "ambiguous"],
        [
            {"read_id": "r1", "sample_id": "s1", "library_id": "lib_1", "technology": "illumina", "genome_id": "T4_strain", "ambiguous": "no"},
            {"read_id": "r2", "sample_id": "s1", "library_id": "lib_1", "technology": "illumina", "genome_id": "T5", "ambiguous": "no"},
        ],
    )
    # 2681598 is a strain under T4 species 10665
    truth = realized_truth_from_read_metadata(
        meta,
        {"T4_strain": 2681598, "T5": 10726},
        parents,
        ranks,
        rank="species",
    )
    assert truth.source == "realized"
    assert truth.abundances == {10665: pytest.approx(0.5), 10726: pytest.approx(0.5)}


def test_realized_truth_rejects_mate_conflicts_unknown_genomes_and_missing_file(tmp_path: Path) -> None:
    bad_mates = tmp_path / "conflict.tsv"
    write_tsv(
        bad_mates,
        ["read_id", "sample_id", "genome_id", "ambiguous"],
        [
            {"read_id": "f1/1", "sample_id": "s1", "genome_id": "T4", "ambiguous": "no"},
            {"read_id": "f1/2", "sample_id": "s1", "genome_id": "T5", "ambiguous": "no"},
        ],
    )
    with pytest.raises(ContractError):
        realized_truth_from_read_metadata(bad_mates, {"T4": 10665, "T5": 10726})

    mixed_ambig = tmp_path / "mixed_ambig.tsv"
    write_tsv(
        mixed_ambig,
        ["read_id", "sample_id", "genome_id", "ambiguous"],
        [
            {"read_id": "f1/1", "sample_id": "s1", "genome_id": "T4", "ambiguous": "no"},
            {"read_id": "f1/2", "sample_id": "s1", "genome_id": "T4", "ambiguous": "yes"},
        ],
    )
    with pytest.raises(ContractError):
        realized_truth_from_read_metadata(mixed_ambig, {"T4": 10665})

    unknown = tmp_path / "unknown.tsv"
    write_tsv(
        unknown,
        ["read_id", "sample_id", "genome_id", "ambiguous"],
        [{"read_id": "f1", "sample_id": "s1", "genome_id": "MISSING", "ambiguous": "no"}],
    )
    with pytest.raises(ContractError):
        realized_truth_from_read_metadata(unknown, {"T4": 10665})

    with pytest.raises(ContractError):
        realized_truth_from_read_metadata(tmp_path / "nope.tsv", {"T4": 10665})


def test_score_profiling_carries_truth_provenance_and_rejects_mismatch() -> None:
    req = requested_truth_from_counts({1: 50, 2: 50}, rank="species", origin="abundance.csv")
    res = score_profiling({1: 0.6, 2: 0.4}, req)
    assert res["truth_source"] == "requested"
    assert res["truth_rank"] == "species"
    assert res["truth_origin"] == "abundance.csv"
    assert res["l1"] == pytest.approx(0.2)

    with pytest.raises(ContractError):
        score_profiling({1: 0.6, 2: 0.4}, req, truth_source="realized")
    with pytest.raises(ContractError):
        score_profiling({1: 0.6, 2: 0.4}, {1: 0.5, 2: 0.5})


def test_compare_requested_vs_realized_quantifies_drift() -> None:
    req = requested_truth_from_counts({1: 50, 2: 50})
    real = ProfilingTruth(abundances={1: 0.75, 2: 0.25}, source="realized", origin="read_to_genome.tsv")
    drift = compare_requested_vs_realized(req, real)
    assert drift["l1"] == pytest.approx(0.5)
    assert drift["bray_curtis"] == pytest.approx(0.25)
    assert drift["jaccard"] == pytest.approx(1.0)

    # Swapping requested/realized raises ContractError
    with pytest.raises(ContractError):
        compare_requested_vs_realized(real, req)


def test_ncbi_pipeline_metric_row_and_comparison_tag_truth_source() -> None:
    row_real = ncbi_pipeline._metric_row(
        "kraken2", "reads", "read_count", {1: 0.7, 2: 0.3}, {1: 0.7, 2: 0.3}, None, truth_source="realized"
    )
    fields = row_real.split("\t")
    assert fields[3] == "realized"
    assert float(fields[4]) == pytest.approx(0.0)

    comp: list[str] = []
    ncbi_pipeline._append_comparison(comp, "kraken2", {1: 0.7}, {1: 0.6}, {1: "TaxonA"}, truth_source="realized")
    assert comp == ["kraken2\trealized\t1\tTaxonA\t0.6\t0.7"]


def test_ncbi_pipeline_realized_truth_returns_none_when_no_metadata(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(ncbi_pipeline, "WORK", tmp_path / "work")
    (tmp_path / "work").mkdir()
    assert ncbi_pipeline._realized_truth({}, {}) is None
