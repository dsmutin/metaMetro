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


@pytest.mark.mandatory
def test_score_profiling_realized_truth_without_explicit_source():
    realized = ProfilingTruth(abundances={10665: 0.6, 10726: 0.4}, source="realized", rank="species", origin="metadata.tsv")
    scores = score_profiling({10665: 0.6, 10726: 0.4}, realized)
    assert scores["truth_source"] == "realized"
    assert scores["truth_rank"] == "species"
    assert scores["truth_origin"] == "metadata.tsv"
    assert scores["l1"] == pytest.approx(0.0)


@pytest.mark.mandatory
def test_truth_validation_edge_cases(tmp_path):
    with pytest.raises(ContractError):
        requested_truth_from_counts({10665: float("nan")})
    with pytest.raises(ContractError):
        requested_truth_from_counts({10665: float("inf")})

    empty_file = tmp_path / "empty.tsv"
    empty_file.write_text("", encoding="utf-8")
    with pytest.raises(ContractError):
        realized_truth_from_read_metadata(empty_file, {"G1": 10665})

    req_species = ProfilingTruth(abundances={10665: 1.0}, source="requested", rank="species")
    real_genus = ProfilingTruth(abundances={10663: 1.0}, source="realized", rank="genus")
    with pytest.raises(ContractError):
        compare_requested_vs_realized(req_species, real_genus)


@pytest.mark.mandatory
def test_stage_compare_real_phage_work_metadata_end_to_end(tmp_path, monkeypatch):
    from metametro.bench.data.universal import ncbi_pipeline

    parents, ranks = load_taxdump_nodes(pinned_taxdump("phage_species_5_x10") / "nodes.dmp")
    scientific = {10665: "Tequatrovirus T4", 10726: "Tequintavirus T5"}

    bench_dir = tmp_path / "phage_bench"
    work_dir = bench_dir / "work"
    (work_dir / "classify").mkdir(parents=True)
    (bench_dir / "ground_truth").mkdir(parents=True)

    # Assembly report uses full versioned accessions
    report_path = tmp_path / "assembly_report.jsonl"
    report_path.write_text(
        '{"accession": "NC_000866.4", "organism": {"organismName": "T4", "taxId": 2681598}}\n'
        '{"accession": "NC_005859.1", "organism": {"organismName": "T5", "taxId": 10726}}\n',
        encoding="utf-8",
    )
    # Requested composition: 50/50
    (work_dir / "abundance.csv").write_text(
        "taxid,N_sample\nNC_000866.4,50\nNC_005859.1,50\n",
        encoding="utf-8",
    )
    # Real phage layout: work/metadata.tsv with genome_id=T4/T5 and ground_truth/taxon_values.tsv
    (work_dir / "metadata.tsv").write_text(
        "read_id\tsample_id\tgenome_id\tambiguous\n"
        "T4_0_0/1\tsample_1\tT4\tno\n"
        "T4_0_0/2\tsample_1\tT4\tno\n"
        "T4_1_0/1\tsample_1\tT4\tno\n"
        "T4_2_0/1\tsample_1\tT4\tno\n"
        "T5_0_0/1\tsample_1\tT5\tno\n",
        encoding="utf-8",
    )
    (bench_dir / "ground_truth" / "taxon_values.tsv").write_text(
        "taxon\trank\tname\tgenome\taccession\trecord_taxid\n"
        "10665\tspecies\tTequatrovirus T4\tT4\tNC_000866.4\t2681598\n"
        "10726\tspecies\tTequintavirus T5\tT5\tNC_005859.1\t10726\n",
        encoding="utf-8",
    )
    # Read classifier outputs match realized composition (75% T4, 25% T5)
    (work_dir / "classify" / "kraken2.output").write_text(
        "C\tr1\t2681598\t100\t2681598:10\n"
        "C\tr2\t2681598\t100\t2681598:10\n"
        "C\tr3\t2681598\t100\t2681598:10\n"
        "C\tr4\t10726\t100\t10726:10\n",
        encoding="utf-8",
    )
    (work_dir / "classify" / "kaiju.output").write_text(
        "C\tr1\t2681598\nC\tr2\t2681598\nC\tr3\t2681598\nC\tr4\t10726\n",
        encoding="utf-8",
    )

    monkeypatch.setattr(ncbi_pipeline, "WORK", work_dir)
    monkeypatch.setattr(ncbi_pipeline, "REPORT_PATH", report_path)
    monkeypatch.setattr(ncbi_pipeline, "_taxdump", lambda: (parents, ranks, scientific))

    def fake_assembly_profiles(_parents, _ranks, _sci, truth, *, truth_source="requested"):
        row = ncbi_pipeline._metric_row("stub_hyp", "cdbg", "length", {10665: 0.75, 10726: 0.25}, truth, None, truth_source=truth_source)
        comp = []
        ncbi_pipeline._append_comparison(comp, "stub_hyp", {10665: 0.75, 10726: 0.25}, truth, scientific, truth_source=truth_source)
        return [(row, comp)]

    monkeypatch.setattr(ncbi_pipeline, "_assembly_profiles", fake_assembly_profiles)

    ncbi_pipeline.stage_compare()

    metrics_lines = (work_dir / "metrics.tsv").read_text(encoding="utf-8").splitlines()
    header = metrics_lines[0].split("\t")
    assert len(header) == 15
    assert header[3] == "truth_source"
    rows = [dict(zip(header, line.split("\t"))) for line in metrics_lines[1:]]
    assert all(len(line.split("\t")) == 15 for line in metrics_lines[1:])

    # Drift row: realized_reads (0.75/0.25) vs requested (0.50/0.50) -> L1 = 0.5
    drift = [r for r in rows if r["method"] == "realized_reads"]
    assert len(drift) == 1
    assert drift[0]["truth_source"] == "requested"
    assert float(drift[0]["l1"]) == pytest.approx(0.5)

    # kraken2, kaiju, stub_hyp scored against both requested (L1=0.5) and realized (L1=0.0)
    by_pair = {(r["method"], r["truth_source"]): r for r in rows}
    for method in ("kraken2", "kaiju", "stub_hyp"):
        assert float(by_pair[(method, "requested")]["l1"]) == pytest.approx(0.5)
        assert float(by_pair[(method, "realized")]["l1"]) == pytest.approx(0.0)

    comp_lines = (work_dir / "comparison.tsv").read_text(encoding="utf-8").splitlines()
    comp_header = comp_lines[0].split("\t")
    assert comp_header == ["method", "truth_source", "taxon_id", "name", "truth", "estimated"]
    assert all(len(line.split("\t")) == 6 for line in comp_lines[1:])
    comp_pairs = {(line.split("\t")[0], line.split("\t")[1]) for line in comp_lines[1:]}
    assert ("realized_reads", "requested") in comp_pairs
    assert ("kraken2", "realized") in comp_pairs
    assert ("stub_hyp", "realized") in comp_pairs


@pytest.mark.mandatory
def test_realized_truth_community_iss_key_and_fastq_fallback(tmp_path, monkeypatch):
    from metametro.bench.data.universal import ncbi_pipeline

    parents, ranks = load_taxdump_nodes(pinned_taxdump("phage_species_5_x10") / "nodes.dmp")
    work_dir = tmp_path / "community" / "work"
    work_dir.mkdir(parents=True)

    report_path = tmp_path / "assembly_report.jsonl"
    report_path.write_text(
        '{"accession": "GCF_001549955.1", "organism": {"organismName": "T4", "taxId": 2681598}}\n'
        '{"accession": "GCF_000005845.2", "organism": {"organismName": "T5", "taxId": 10726}}\n',
        encoding="utf-8",
    )
    monkeypatch.setattr(ncbi_pipeline, "WORK", work_dir)
    monkeypatch.setattr(ncbi_pipeline, "REPORT_PATH", report_path)

    # 1) Metadata with iss_key and iss_key|contig tokens
    (work_dir / "reads").mkdir()
    meta_path = work_dir / "reads" / "metadata.tsv"
    meta_path.write_text(
        "read_id\tsample_id\tgenome_id\tambiguous\n"
        "r1/1\ts1\tGCF_001549955\tno\n"
        "r2/1\ts1\tGCF_001549955|0\tno\n"
        "r3/1\ts1\tGCF_000005845|1\tno\n",
        encoding="utf-8",
    )
    realized = ncbi_pipeline._realized_truth(parents, ranks)
    assert realized is not None
    assert realized.source == "realized"
    assert realized.total_fragments == 3
    assert realized.abundances[10665] == pytest.approx(2 / 3)
    assert realized.abundances[10726] == pytest.approx(1 / 3)

    # 2) Without metadata TSV, recover realized truth from Samovar ISS FASTQ headers
    meta_path.unlink()
    iss_dir = work_dir / "iss" / "initial"
    iss_dir.mkdir(parents=True)
    (iss_dir / "sample_full_R1.fastq").write_text(
        "@GCF_001549955|0_0_0/1\nACGT\n+\nIIII\n"
        "@GCF_000005845|0_1_0/1\nACGT\n+\nIIII\n"
        "@GCF_000005845|1_2_0/1\nACGT\n+\nIIII\n",
        encoding="utf-8",
    )
    (iss_dir / "sample_full_R2.fastq").write_text(
        "@GCF_001549955|0_0_0/2\nACGT\n+\nIIII\n"
        "@GCF_000005845|0_1_0/2\nACGT\n+\nIIII\n"
        "@GCF_000005845|1_2_0/2\nACGT\n+\nIIII\n",
        encoding="utf-8",
    )
    realized_fq = ncbi_pipeline._realized_truth(parents, ranks)
    assert realized_fq is not None
    assert realized_fq.source == "realized"
    assert realized_fq.origin == "sample_full_R1.fastq"
    assert realized_fq.total_fragments == 3
    assert realized_fq.abundances[10665] == pytest.approx(1 / 3)
    assert realized_fq.abundances[10726] == pytest.approx(2 / 3)
