"""Mandatory: raw and enriched input variants of the synthetic benchmarks (#1175)."""

from __future__ import annotations

import inspect
from pathlib import Path

import pytest

from metametro.bench import build
from metametro.bench import sample_variants
from metametro.errors import ContractError
from metametro.tables import read_yaml

pytestmark = pytest.mark.mandatory

SYNTHETIC = sorted(sample_variants.SYNTHETIC_BENCHES)
HAND_BUILT = sorted(sample_variants.HAND_BUILT_BUBBLE_BENCHES)


def _build(name: str, root: Path, variant: str | None) -> tuple[Path, str]:
    root.mkdir(parents=True, exist_ok=True)
    out = root / f"{name}_{variant or 'default'}"
    result = build(name, outdir=out, input_variant=variant)
    return out, result.identity


def _sample_ids(bench: Path) -> set[str]:
    rows = (bench / "cfa" / "colors.tsv").read_text(encoding="utf-8").splitlines()[1:]
    return {row.split("\t")[0] for row in rows if row.split("\t")[1] == "sample"}


def _node_samples(bench: Path) -> dict[str, set[str]]:
    samples = _sample_ids(bench)
    lines = (bench / "cfa" / "nodes.tsv").read_text(encoding="utf-8").splitlines()
    colour_at = lines[0].split("\t").index("color_set")
    out = {}
    for line in lines[1:]:
        cells = line.split("\t")
        colours = {c for c in cells[colour_at].split(",") if c}
        out[cells[0]] = colours & samples
    return out


@pytest.mark.parametrize("name", SYNTHETIC)
def test_variants_build_and_differ_in_identity_and_manifest(name: str, tmp_path: Path) -> None:
    raw, raw_id = _build(name, tmp_path, "raw")
    enriched, enriched_id = _build(name, tmp_path, "enriched")
    default, default_id = _build(name, tmp_path, None)
    assert raw_id != enriched_id
    assert (raw / "identity.sha256").read_text().split()[0] == raw_id
    raw_manifest = read_yaml(raw / "manifest.yaml")
    enriched_manifest = read_yaml(enriched / "manifest.yaml")
    assert raw_manifest["input_variant"] == "raw"
    assert enriched_manifest["input_variant"] == "enriched"
    assert raw_manifest["identity"] == raw_id and enriched_manifest["identity"] == enriched_id
    assert not _sample_ids(raw), "raw keeps only the generated coverage"
    assert _sample_ids(enriched), "enriched carries a sample layer from synthetic reads"
    assert "input_variant" not in read_yaml(default / "manifest.yaml")
    assert default_id not in {raw_id, enriched_id}


@pytest.mark.parametrize("name", HAND_BUILT)
def test_conditional_samples_are_reproducible_and_split_branches(name: str, tmp_path: Path) -> None:
    first, first_id = _build(name, tmp_path / "a", "enriched")
    second, second_id = _build(name, tmp_path / "b", "enriched")
    assert first_id == second_id
    assert (first / "reads" / "conditional_samples.fastq").read_bytes() == (
        second / "reads" / "conditional_samples.fastq"
    ).read_bytes()
    if name == "bubble_shared_2":
        return  # a single path, no branches to split
    distinct = {frozenset(v) for v in _node_samples(first).values() if v}
    assert len(distinct) >= 2, "branches of a bubble get different samples"


@pytest.mark.parametrize("name", SYNTHETIC)
def test_sample_layer_does_not_come_from_gold(name: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    baseline, baseline_id = _build(name, tmp_path / "base", "enriched")
    baseline_nodes = _node_samples(baseline)

    def guard(path: object) -> None:
        parts = Path(str(path)).parts
        if "ground_truth" not in parts or "reads" in parts:
            return
        frame = inspect.currentframe()
        while frame is not None:
            if Path(frame.f_code.co_filename).name == "sample_variants.py":
                raise AssertionError(f"sample variant read {path}")
            frame = frame.f_back

    original_read_text = Path.read_text
    original_read_bytes = Path.read_bytes
    original_open = Path.open

    def read_text(self: Path, *args: object, **kwargs: object) -> str:
        guard(self)
        return original_read_text(self, *args, **kwargs)

    def read_bytes(self: Path) -> bytes:
        guard(self)
        return original_read_bytes(self)

    def open_(self: Path, *args: object, **kwargs: object):  # type: ignore[no-untyped-def]
        mode = str(args[0] if args else kwargs.get("mode", "r"))
        if "r" in mode or "+" in mode:
            guard(self)
        return original_open(self, *args, **kwargs)

    monkeypatch.setattr(Path, "read_text", read_text)
    monkeypatch.setattr(Path, "read_bytes", read_bytes)
    monkeypatch.setattr(Path, "open", open_)
    source = inspect.getsource(sample_variants)
    assert "ground_truth" not in source.replace("``ground_truth/``", "")
    again, again_id = _build(name, tmp_path / "again", "enriched")
    monkeypatch.undo()
    assert again_id == baseline_id
    assert _node_samples(again) == baseline_nodes


def test_input_variant_is_rejected_outside_synthetic_benchmarks(tmp_path: Path) -> None:
    with pytest.raises(ContractError, match="synthetic"):
        build("mock_bubble", outdir=tmp_path / "mock", input_variant="raw")
    with pytest.raises(ContractError, match="input_variant"):
        build("bubble_strain_2", outdir=tmp_path / "bad", input_variant="gold")


def test_variants_keep_gold_unchanged(tmp_path: Path) -> None:
    digests = set()
    for variant in (None, "raw", "enriched"):
        out, _ = _build("bubble_strain_2", tmp_path, variant)
        digests.add((out / "gold.sha256").read_text().strip())
    assert len(digests) == 1


def test_enriched_identity_follows_the_written_sample_layer(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    _, baseline = _build("bubble_strain_2", tmp_path / "base", "enriched")

    monkeypatch.setattr(sample_variants, "READS_PER_PATH", sample_variants.READS_PER_PATH + 1)
    changed_reads, reads_id = _build("bubble_strain_2", tmp_path / "reads", "enriched")
    monkeypatch.undo()
    assert reads_id != baseline
    base_dir = tmp_path / "base" / "bubble_strain_2_enriched"
    assert (changed_reads / "reads" / "conditional_samples.fastq").read_bytes() != (
        base_dir / "reads" / "conditional_samples.fastq"
    ).read_bytes()

    original = sample_variants.path_samples

    def swapped(graph: object, paths: list[list[str]]) -> list[str]:
        swap = {"sample_0": "sample_1", "sample_1": "sample_0"}
        return [swap.get(sample, sample) for sample in original(graph, paths)]

    monkeypatch.setattr(sample_variants, "path_samples", swapped)
    changed_samples, swapped_id = _build("bubble_strain_2", tmp_path / "swap", "enriched")
    monkeypatch.undo()
    assert swapped_id != baseline
    assert (changed_samples / "cfa" / "nodes.tsv").read_bytes() != (base_dir / "cfa" / "nodes.tsv").read_bytes()


def test_n50_enriched_covers_every_node_edge_and_separates_branches(tmp_path: Path) -> None:
    bench, _ = _build("bubble_strain_3_n50", tmp_path, "enriched")
    samples = _sample_ids(bench)

    def table(name: str) -> tuple[list[str], list[list[str]], int]:
        lines = (bench / "cfa" / name).read_text(encoding="utf-8").splitlines()
        header = lines[0].split("\t")
        return header, [line.split("\t") for line in lines[1:]], header.index("color_set")

    _, nodes, node_colour = table("nodes.tsv")
    _, edges, edge_colour = table("edges.tsv")
    assert len(nodes) == 205 and len(edges) == 210
    assert [row[0] for row in nodes if not (set(row[node_colour].split(",")) & samples)] == []
    assert [row[0] for row in edges if not (set(row[edge_colour].split(",")) & samples)] == []

    components: dict[str, list[list[str]]] = {}
    for row in nodes:
        components.setdefault(row[0][:4], []).append(row)
    assert len(components) == 50
    three_branch = set()
    for name, rows in components.items():
        branches = [row for row in rows if not row[0].endswith(("S", "T"))]
        branch_samples = [frozenset(set(row[node_colour].split(",")) & samples) for row in branches]
        assert all(len(item) == 1 for item in branch_samples), name
        assert len(set(branch_samples)) == len(branch_samples), name
        if len(branches) == 3:
            three_branch.add(name)
    assert three_branch == {"B021", "B022", "B023", "B024", "B025"}
