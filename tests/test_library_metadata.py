"""Tests for explicit library_id and technology metadata (#1361)."""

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
from metametro.contracts import load_read_metadata, simulate_metagenome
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
