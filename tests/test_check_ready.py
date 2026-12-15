"""Mandatory: ``metametro.bench.check_ready`` reports all missing prerequisites at once."""

from __future__ import annotations

import importlib
from pathlib import Path

import pytest

from metametro.bench import build, check_ready
from metametro.errors import ContractError

pytestmark = pytest.mark.mandatory


def test_check_ready_inprocess_is_always_empty() -> None:
    assert check_ready("bubble_strain_2") == []


def test_check_ready_unknown_bench_raises() -> None:
    with pytest.raises(ContractError):
        check_ready("no_such_bench")


def test_check_ready_phage_collects_genomes_programs_and_pin_together(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr("metametro.bench.data.universal.catalog.shutil.which", lambda _name: None)
    monkeypatch.setattr(
        "metametro.bench.kraken_pin.kraken_pin",
        lambda _name: (_ for _ in ()).throw(ContractError(["the Kraken2 pin is incomplete"])),
    )
    problems = check_ready("phage_10", root=tmp_path)
    joined = "\n".join(problems)
    assert "metametro benchfetch phage_species_5_x10" in joined
    assert "samovar" in joined and "megahit" in joined
    assert "Kraken2 pin is incomplete" in joined


def test_build_execute_raises_same_errors_as_check_ready(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(importlib.import_module("metametro.bench.build"), "repo_root", lambda: tmp_path)
    monkeypatch.setattr("metametro.bench.data.universal.catalog.shutil.which", lambda _name: None)
    expected = check_ready("phage_10", root=tmp_path)
    assert len(expected) >= 3
    with pytest.raises(ContractError) as exc_info:
        build("phage_10", outdir=tmp_path / "out", execute=True)
    assert exc_info.value.errors == expected
    assert not (tmp_path / "out").exists()


def test_check_ready_external_roxel_and_spb(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr("metametro.bench.data.universal.catalog.shutil.which", lambda _name: None)
    assert any("Rscript" in item for item in check_ready("roxel"))

    assert any("--gtfs" in item for item in check_ready("spb_ground_transit"))
    gtfs = tmp_path / "feed.zip"
    gtfs.write_bytes(b"PK")
    assert check_ready("spb_ground_transit", gtfs=gtfs) == []


def test_check_ready_community_reports_missing_programs(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr("metametro.bench.data.universal.catalog.shutil.which", lambda _name: None)
    problems = check_ready("3domain_genus_75")
    assert len(problems) == 1
    assert "datasets" in problems[0] and "samovar" in problems[0] and "megahit" in problems[0]


def test_check_ready_does_not_require_repo_root_for_inprocess_or_roxel(monkeypatch: pytest.MonkeyPatch) -> None:
    """F1: ``check_ready`` does not call ``repo_root()`` for inprocess, ``roxel``, or ``spb_ground_transit``."""
    import importlib

    build_mod = importlib.import_module("metametro.bench.build")

    monkeypatch.setattr(build_mod, "repo_root", lambda: (_ for _ in ()).throw(ContractError(["pass --outdir"])))
    assert check_ready("bubble_strain_2") == []
    monkeypatch.setattr(build_mod, "require_programs", lambda _spec, _progs: None)
    assert check_ready("roxel") == []
    assert check_ready("spb_ground_transit") == [
        "spb_ground_transit needs an existing GTFS zip passed as --gtfs"
    ]


def test_check_ready_half_community_checks_parent_classifier_db_fasta(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """F2: child/half communities check ancestor classifier-DB FASTA and do not require ``datasets``."""
    import importlib

    build_mod = importlib.import_module("metametro.bench.build")

    seen_programs: list[tuple[str, ...]] = []
    monkeypatch.setattr(build_mod, "require_programs", lambda _spec, progs: seen_programs.append(tuple(progs)))
    real_root = build_mod.repo_root()
    # Provide child FASTA files in tmp_path, omit parent-only FASTA files
    pins_src = real_root / "src" / "metametro" / "bench" / "data" / "pins"
    fake_pins = tmp_path / "src" / "metametro" / "bench" / "data" / "pins"
    fake_pins.parent.mkdir(parents=True, exist_ok=True)
    fake_pins.symlink_to(pins_src)
    (tmp_path / "data" / "raw" / "fasta").mkdir(parents=True)
    for row in build_mod.load_pairs(pins_src / "3domain_genus_75_half" / "accessions.tsv"):
        (tmp_path / "data" / "raw" / "fasta" / f"{row['accession']}.fna").write_text(">x\nACGT\n", encoding="utf-8")
    (tmp_path / "data" / "raw" / "3domain_genus_75_assembly_data_report.jsonl").write_text("{}\n", encoding="utf-8")

    missing = check_ready("3domain_genus_75_half", root=tmp_path)
    assert seen_programs == [("samovar", "megahit", "megahit_toolkit")]
    assert any("reuses FASTA from 3domain_genus_75" in msg for msg in missing)
