"""End-to-end Contracts 1–7 pipeline entry for ``metametro``."""

from __future__ import annotations

import csv
import tempfile
from pathlib import Path
from typing import Any

from metametro.contracts import (
    CONTRACTS,
    colour_by_reads,
    dbg_from_sequences,
    load_genomes,
    read_fastq,
    run_ds,
    simulate_metagenome,
)
from metametro.converters import cdbg_to_cgt, cfa_to_cdbg
from metametro.errors import ContractError
from metametro.formats.cdbg import validate_cdbg
from metametro.formats.cfa import validate_cfa
from metametro.formats.cgt import validate_cgt
from metametro.identity import assert_cgt_matches_cdbg

_MOCK_GENOMES: dict[str, str] = {
    "genome_001": "AAAATTTTACGTACGTACGTACGTCCCCGGGG",
    "genome_002": "TTTTAAAAACGTACGTACGTACGTGGGGCCCC",
}


def _default_abundances(genome_ids: list[str]) -> list[tuple[str, str, int]]:
    rows: list[tuple[str, str, int]] = []
    for idx, genome_id in enumerate(sorted(genome_ids)):
        rows.append(("sample_1", genome_id, 4 if idx % 2 == 0 else 2))
        rows.append(("sample_2", genome_id, 2 if idx % 2 == 0 else 4))
    return rows


def _load_or_simulate_reads(
    input_path: str | Path | None,
    work_dir: Path,
    *,
    read_length: int,
    seed: int,
) -> tuple[list[tuple[str, str]], list[tuple[str, str, str]], list[str]]:
    """Run Contract 1 (simulate from genomes, or read existing FASTQ/bench reads)."""
    if input_path is None:
        genomes = _MOCK_GENOMES
        sim_dir = work_dir / "sim"
        outputs = simulate_metagenome(
            genomes,
            _default_abundances(list(genomes)),
            sim_dir,
            read_length=read_length,
            seed=seed,
        )
        return _reads_from_sim(outputs["reads"], outputs["metadata"])

    target = Path(input_path)
    if not target.exists():
        raise ContractError([f"input_path does not exist: {target}"])

    if target.is_file():
        if target.suffix.lower() in {".fq", ".fastq"}:
            seqs = read_fastq(target)
            tagged = [(rid, "sample_1", seq) for rid, seq in seqs]
            return seqs, tagged, ["sample_1"]
        raise ContractError([f"Unsupported input file (expected FASTQ or genome directory): {target}"])

    # Directory: either FASTA genomes or an existing reads/ directory
    fasta_files = [
        p for p in sorted(target.iterdir()) if p.is_file() and p.suffix.lower() in {".fa", ".fna", ".fasta"}
    ]
    if fasta_files:
        genomes = load_genomes(target)
        sim_dir = work_dir / "sim"
        outputs = simulate_metagenome(
            genomes,
            _default_abundances(list(genomes)),
            sim_dir,
            read_length=read_length,
            seed=seed,
        )
        return _reads_from_sim(outputs["reads"], outputs["metadata"])

    for fastq_candidate, meta_candidate in [
        (target / "reads" / "reads.fastq", target / "reads" / "metadata.tsv"),
        (target / "reads.fastq", target / "metadata.tsv"),
    ]:
        if fastq_candidate.is_file():
            if meta_candidate.is_file():
                return _reads_from_sim(fastq_candidate, meta_candidate)
            seqs = read_fastq(fastq_candidate)
            tagged = [(rid, "sample_1", seq) for rid, seq in seqs]
            return seqs, tagged, ["sample_1"]

    raise ContractError([f"input_path directory has neither FASTA genomes nor reads.fastq: {target}"])


def _reads_from_sim(
    fastq_path: Path, metadata_path: Path
) -> tuple[list[tuple[str, str]], list[tuple[str, str, str]], list[str]]:
    seqs = read_fastq(fastq_path)
    sample_by_read: dict[str, str] = {}
    with metadata_path.open("r", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            read_id = row.get("read_id", "").strip()
            sample_id = row.get("sample_id", "").strip() or "sample_1"
            if read_id:
                sample_by_read[read_id] = sample_id
    tagged = [(rid, sample_by_read.get(rid, "sample_1"), seq) for rid, seq in seqs]
    samples = sorted({sample_id for _, sample_id, _ in tagged}) or ["sample_1"]
    return seqs, tagged, samples


def run_pipeline(
    input_path: str | Path | None = None,
    *,
    k: int = 8,
    read_length: int = 16,
    epochs: int = 5,
    seed: int = 1,
) -> dict[str, Any]:
    """Run Contracts 1–7 end-to-end and return structured stage counts and contract metadata.

    When ``input_path`` is ``None``, executes the canonical two-genome in-process mock.
    When ``input_path`` is a directory of FASTA genomes, a FASTQ file, or a bench reads
    directory, runs Contracts 1–7 on that input.
    """
    if epochs <= 0:
        raise ContractError([f"epochs must be positive, got {epochs}"])
    if seed < 0:
        raise ContractError([f"seed must be non-negative, got {seed}"])
    with tempfile.TemporaryDirectory(prefix="metametro_pipeline_") as tmp:
        seqs, tagged_reads, samples = _load_or_simulate_reads(
            input_path,
            Path(tmp),
            read_length=read_length,
            seed=seed,
        )
        if not seqs:
            raise ContractError(["Contract 1 produced no reads"])
        graph_id = "metametro_pipeline" if input_path is None else Path(input_path).stem
        cfa = dbg_from_sequences(seqs, k=k, graph_id=graph_id)
        validate_cfa(cfa)
        cfa = colour_by_reads(
            cfa,
            tagged_reads,
            samples,
            min_vertex_depth=1,
            min_edge_kmer_density=1,
        )
        validate_cfa(cfa)
        cdbg = cfa_to_cdbg(cfa)
        validate_cdbg(cdbg)
        sample_colors = [int(meta["color_id"]) for meta in cdbg.colors if meta["namespace"] == "sample"]
        sample_index = {cid: idx + 1 for idx, cid in enumerate(sorted(sample_colors))}
        node_labels = {}
        for unitig in cdbg.unitigs:
            hits = [cid for cid in unitig.color_ids if cid in sample_index]
            node_labels[unitig.unitig_id] = sample_index[hits[0]] if len(hits) == 1 else 0
        cgt = cdbg_to_cgt(cdbg, node_labels=node_labels)
        validate_cgt(cgt)
        assert_cgt_matches_cdbg(cgt, cdbg)
        ds_result = run_ds(cgt, epochs=epochs, seed=seed, backend="numpy")

    return {
        "status": "ok",
        "ok": True,
        "input_path": None if input_path is None else str(input_path),
        "contracts": dict(CONTRACTS),
        "stages": {
            "reads": len(seqs),
            "cfa_nodes": len(cfa.nodes),
            "cfa_edges": len(cfa.edges),
            "cfa_colors": len(cfa.colors),
            "cdbg_unitigs": len(cdbg.unitigs),
            "cdbg_links": len(cdbg.links),
            "cgt_nodes": int(cgt.num_nodes),
            "cgt_edges": int(cgt.num_edges),
            "ds_predictions": int(ds_result["metadata"]["num_predictions"]),
        },
        "ds_backend": ds_result["metadata"]["backend"],
    }
