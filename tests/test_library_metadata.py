"""Tests for library metadata (#1361), interleaved FASTQ, and read_id uniqueness (#1367)."""

from __future__ import annotations

from pathlib import Path

import pytest

from metametro.bench import (
    LibrarySpec,
    bench_libraries,
    build,
    canonical_gold,
    canonical_identity,
    resolve,
)
from metametro.bench.spec import BenchSpec
from metametro.baseline import run_pipeline
from metametro.contracts import deinterleave_fastq, load_read_metadata, read_fastq, simulate_metagenome
from metametro.errors import ContractError
from metametro.fixtures import synthetic_genomes
from metametro.tables import read_tsv, read_yaml, write_tsv, write_yaml

pytestmark = pytest.mark.mandatory


def test_library_spec_validation_and_roundtrip() -> None:
    lib = LibrarySpec(library_id="lib_ont", technology="ont", layout="SE", sample_id="sample_1")
    as_dict = lib.to_manifest_dict()
    assert as_dict == {
        "library_id": "lib_ont",
        "technology": "ont",
        "layout": "SE",
        "sample_id": "sample_1",
    }
    assert LibrarySpec.from_manifest_dict(as_dict) == lib

    minimal = LibrarySpec(library_id="lib_1", technology="illumina")
    assert minimal.to_manifest_dict() == {"library_id": "lib_1", "technology": "illumina"}
    assert LibrarySpec.from_manifest_dict(minimal.to_manifest_dict()) == minimal

    with pytest.raises(ContractError):
        LibrarySpec(library_id="", technology="illumina")
    with pytest.raises(ContractError):
        LibrarySpec(library_id="lib_1", technology="  ")
    with pytest.raises(ContractError):
        LibrarySpec(library_id="lib_1", technology="illumina", layout="interleaved")


def test_bench_spec_rejects_duplicate_library_ids() -> None:
    with pytest.raises(ContractError):
        BenchSpec(
            name="hybrid_dup",
            assembler="inprocess",
            properties="k5",
            summary="dup",
            scoring=("assembly",),
            kind="inprocess",
            libraries=(
                LibrarySpec(library_id="lib_1", technology="illumina", layout="PE"),
                LibrarySpec(library_id="lib_1", technology="ont", layout="SE"),
            ),
        )


def test_registry_declares_libraries_for_read_and_community_benches() -> None:
    assert resolve("bubble_reads_2").libraries == (
        LibrarySpec(library_id="lib_1", technology="synthetic", layout="SE"),
    )
    assert resolve("synthetic_reads_2").libraries == (
        LibrarySpec(library_id="lib_1", technology="synthetic", layout="SE"),
    )
    assert resolve("phage_species_5").libraries == (
        LibrarySpec(library_id="lib_1", technology="illumina", layout="PE"),
    )
    assert resolve("phage_species_5_x10").libraries == (
        LibrarySpec(library_id="lib_1", technology="illumina", layout="PE"),
    )
    assert resolve("4domain_family_100").libraries == (
        LibrarySpec(library_id="lib_1", technology="illumina", layout="PE"),
    )
    # Non-read benches have no libraries.
    assert resolve("bubble_strain_2").libraries == ()
    assert resolve("roxel").libraries == ()
    assert resolve("spb_ground_transit").libraries == ()


def test_build_writes_libraries_without_changing_canonical_digests(tmp_path: Path) -> None:
    reads_dir = tmp_path / "bubble_reads_2"
    result = build("bubble_reads_2", outdir=reads_dir)
    assert result.identity == canonical_identity("bubble_reads_2")
    manifest = read_yaml(reads_dir / "manifest.yaml")
    assert manifest["gold_sha256"] == canonical_gold("bubble_reads_2")
    assert manifest["libraries"] == [
        {"library_id": "lib_1", "technology": "synthetic", "layout": "SE"},
    ]
    assert bench_libraries(reads_dir) == (
        LibrarySpec(library_id="lib_1", technology="synthetic", layout="SE"),
    )

    non_read_dir = tmp_path / "bubble_strain_2"
    build("bubble_strain_2", outdir=non_read_dir)
    non_read_manifest = read_yaml(non_read_dir / "manifest.yaml")
    assert "libraries" not in non_read_manifest
    assert bench_libraries(non_read_dir) == ()


def test_bench_libraries_supports_hybrid_multi_library_manifest(tmp_path: Path) -> None:
    write_yaml(
        tmp_path / "manifest.yaml",
        {
            "bench": "hybrid_community",
            "gold_namespaces": ["taxon"],
            "libraries": [
                {"library_id": "lib_illumina", "technology": "illumina", "layout": "PE", "sample_id": "comm_1"},
                {"library_id": "lib_ont", "technology": "ont", "layout": "SE", "sample_id": "comm_1"},
            ],
        },
    )
    libs = bench_libraries(tmp_path)
    assert libs == (
        LibrarySpec(library_id="lib_illumina", technology="illumina", layout="PE", sample_id="comm_1"),
        LibrarySpec(library_id="lib_ont", technology="ont", layout="SE", sample_id="comm_1"),
    )


def test_bench_libraries_legacy_and_invalid_manifests(tmp_path: Path) -> None:
    # Missing manifest.yaml -> empty tuple
    assert bench_libraries(tmp_path / "missing") == ()

    # Legacy manifest without libraries key -> empty tuple
    legacy = tmp_path / "legacy"
    legacy.mkdir()
    write_yaml(legacy / "manifest.yaml", {"bench": "bubble_reads_2", "gold_namespaces": ["taxon"]})
    assert bench_libraries(legacy) == ()

    # Duplicate library_id in manifest -> ContractError
    dup = tmp_path / "dup"
    dup.mkdir()
    write_yaml(
        dup / "manifest.yaml",
        {
            "libraries": [
                {"library_id": "lib_1", "technology": "illumina"},
                {"library_id": "lib_1", "technology": "ont"},
            ]
        },
    )
    with pytest.raises(ContractError):
        bench_libraries(dup)

    # Non-list libraries -> ContractError
    bad = tmp_path / "bad"
    bad.mkdir()
    write_yaml(bad / "manifest.yaml", {"libraries": "illumina"})
    with pytest.raises(ContractError):
        bench_libraries(bad)


def test_simulate_metagenome_writes_library_and_technology_columns(tmp_path: Path) -> None:
    genomes = synthetic_genomes()
    paths = simulate_metagenome(
        genomes,
        [("sample_1", "genome_001", 2), ("sample_1", "genome_002", 1)],
        tmp_path,
        read_length=16,
        seed=1,
        library_id="lib_ont_1",
        technology="ont",
    )
    headers, rows = read_tsv(paths["metadata"])
    assert headers == ["read_id", "sample_id", "library_id", "technology", "genome_id", "ambiguous"]
    assert len(rows) == 3
    assert all(r["library_id"] == "lib_ont_1" and r["technology"] == "ont" for r in rows)

    truth_headers, truth_rows = read_tsv(paths["ground_truth"])
    assert truth_headers == ["read_id", "sample_id", "genome_id", "ambiguous"]
    assert len(truth_rows) == 3

    loaded = load_read_metadata(paths["metadata"])
    assert len(loaded) == 3
    assert loaded[0]["library_id"] == "lib_ont_1"
    assert loaded[0]["technology"] == "ont"


def test_load_read_metadata_backwards_compatible_with_legacy_4_column_tsv(tmp_path: Path) -> None:
    legacy_path = tmp_path / "metadata.tsv"
    write_tsv(
        legacy_path,
        ["read_id", "sample_id", "genome_id", "ambiguous"],
        [{"read_id": "r1", "sample_id": "s1", "genome_id": "g1", "ambiguous": "no"}],
    )
    rows = load_read_metadata(legacy_path)
    assert rows == [
        {
            "read_id": "r1",
            "sample_id": "s1",
            "genome_id": "g1",
            "ambiguous": "no",
            "library_id": "",
            "technology": "",
        }
    ]


def test_load_read_metadata_rejects_duplicate_and_empty_read_id(tmp_path: Path) -> None:
    dup_path = tmp_path / "dup.tsv"
    write_tsv(
        dup_path,
        ["read_id", "sample_id", "genome_id", "ambiguous"],
        [
            {"read_id": "r1", "sample_id": "s1", "genome_id": "g1", "ambiguous": "no"},
            {"read_id": "r1", "sample_id": "s1", "genome_id": "g2", "ambiguous": "no"},
        ],
    )
    with pytest.raises(ContractError, match="duplicate read_id: r1"):
        load_read_metadata(dup_path)

    empty_path = tmp_path / "empty.tsv"
    write_tsv(
        empty_path,
        ["read_id", "sample_id", "genome_id", "ambiguous"],
        [{"read_id": "  ", "sample_id": "s1", "genome_id": "g1", "ambiguous": "no"}],
    )
    with pytest.raises(ContractError, match="empty read_id"):
        load_read_metadata(empty_path)


def test_baseline_pipeline_rejects_duplicate_read_id_in_metadata(tmp_path: Path) -> None:
    reads_dir = tmp_path / "reads"
    reads_dir.mkdir()
    (reads_dir / "reads.fastq").write_text(
        "@r1\nAAAATTTTACGTACGT\n+\nIIIIIIIIIIIIIIII\n"
        "@r2\nTTTTAAAAACGTACGT\n+\nIIIIIIIIIIIIIIII\n",
        encoding="utf-8",
    )
    write_tsv(
        reads_dir / "metadata.tsv",
        ["read_id", "sample_id", "genome_id", "ambiguous"],
        [
            {"read_id": "r1", "sample_id": "s1", "genome_id": "g1", "ambiguous": "no"},
            {"read_id": "r1", "sample_id": "s2", "genome_id": "g1", "ambiguous": "no"},
        ],
    )
    with pytest.raises(ContractError, match="duplicate read_id: r1"):
        run_pipeline(tmp_path, k=8, epochs=1)


def test_deinterleave_fastq_splits_slash_mates_to_r1_r2(tmp_path: Path) -> None:
    interleaved = tmp_path / "interleaved.fastq"
    interleaved.write_text(
        "@frag1/1\nACGTACGT\n+\nIIIIIIII\n"
        "@frag1/2\nTGCATGCA\n+\nIIIIIIII\n"
        "@frag2/1\nAAAACCCC\n+\nIIIIIIII\n"
        "@frag2/2\nGGGGTTTT\n+\nIIIIIIII\n",
        encoding="utf-8",
    )
    r1, r2 = deinterleave_fastq(interleaved, tmp_path / "out" / "R1.fastq", tmp_path / "out" / "R2.fastq")
    assert read_fastq(r1) == [("frag1/1", "ACGTACGT"), ("frag2/1", "AAAACCCC")]
    assert read_fastq(r2) == [("frag1/2", "TGCATGCA"), ("frag2/2", "GGGGTTTT")]


def test_deinterleave_fastq_splits_illumina_comment_and_bare_mates(tmp_path: Path) -> None:
    casava = tmp_path / "casava.fastq"
    casava.write_text(
        "@inst:1 1:N:0:ACT\nACGTACGT\n+\nIIIIIIII\n"
        "@inst:1 2:N:0:ACT\nTGCATGCA\n+\nIIIIIIII\n",
        encoding="utf-8",
    )
    r1, r2 = deinterleave_fastq(casava, tmp_path / "c1.fq", tmp_path / "c2.fq")
    assert read_fastq(r1) == [("inst:1", "ACGTACGT")]
    assert read_fastq(r2) == [("inst:1", "TGCATGCA")]

    bare = tmp_path / "bare.fastq"
    bare.write_text(
        "@fragA\nACGTACGT\n+\nIIIIIIII\n"
        "@fragA\nTGCATGCA\n+\nIIIIIIII\n",
        encoding="utf-8",
    )
    b1, b2 = deinterleave_fastq(bare, tmp_path / "b1.fq", tmp_path / "b2.fq")
    assert read_fastq(b1) == [("fragA", "ACGTACGT")]
    assert read_fastq(b2) == [("fragA", "TGCATGCA")]


def test_deinterleave_fastq_rejects_odd_mismatched_and_duplicate_fragments(tmp_path: Path) -> None:
    odd = tmp_path / "odd.fastq"
    odd.write_text("@frag1/1\nACGT\n+\nIIII\n", encoding="utf-8")
    with pytest.raises(ContractError, match="even number"):
        deinterleave_fastq(odd, tmp_path / "r1.fq", tmp_path / "r2.fq")

    mismatch = tmp_path / "mismatch.fastq"
    mismatch.write_text(
        "@frag1/1\nACGT\n+\nIIII\n"
        "@frag2/2\nTGCA\n+\nIIII\n",
        encoding="utf-8",
    )
    with pytest.raises(ContractError, match="mate pair mismatch"):
        deinterleave_fastq(mismatch, tmp_path / "r1.fq", tmp_path / "r2.fq")

    wrong_order = tmp_path / "wrong_order.fastq"
    wrong_order.write_text(
        "@frag1/2\nACGT\n+\nIIII\n"
        "@frag1/1\nTGCA\n+\nIIII\n",
        encoding="utf-8",
    )
    with pytest.raises(ContractError, match="expected mate 1 then mate 2"):
        deinterleave_fastq(wrong_order, tmp_path / "r1.fq", tmp_path / "r2.fq")

    dup_frag = tmp_path / "dup_frag.fastq"
    dup_frag.write_text(
        "@frag1/1\nACGT\n+\nIIII\n"
        "@frag1/2\nTGCA\n+\nIIII\n"
        "@frag1/1\nAAAA\n+\nIIII\n"
        "@frag1/2\nTTTT\n+\nIIII\n",
        encoding="utf-8",
    )
    with pytest.raises(ContractError, match="duplicate fragment id: frag1"):
        deinterleave_fastq(dup_frag, tmp_path / "r1.fq", tmp_path / "r2.fq")

    same_out = tmp_path / "same.fq"
    with pytest.raises(ContractError, match="distinct paths"):
        deinterleave_fastq(odd, same_out, same_out)


def test_read_fastq_rejects_interleaved_by_default_and_allows_explicit_opt_in(tmp_path: Path) -> None:
    interleaved = tmp_path / "interleaved.fastq"
    interleaved.write_text(
        "@frag1/1\nACGTACGT\n+\nIIIIIIII\n"
        "@frag1/2\nTGCATGCA\n+\nIIIIIIII\n",
        encoding="utf-8",
    )
    with pytest.raises(ContractError, match="interleaved FASTQ"):
        read_fastq(interleaved)

    records = read_fastq(interleaved, allow_interleaved=True)
    assert records == [("frag1/1", "ACGTACGT"), ("frag1/2", "TGCATGCA")]


def test_read_fastq_accepts_single_end_and_r1_only_files(tmp_path: Path) -> None:
    r1_only = tmp_path / "R1.fastq"
    r1_only.write_text(
        "@frag1/1\nACGTACGT\n+\nIIIIIIII\n"
        "@frag2/1\nTGCATGCA\n+\nIIIIIIII\n",
        encoding="utf-8",
    )
    assert read_fastq(r1_only) == [("frag1/1", "ACGTACGT"), ("frag2/1", "TGCATGCA")]
