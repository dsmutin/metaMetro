"""Hybrid ONT (metaFlye) + Illumina (MEGAHIT) benchmark builder and ground-truth writer (#297, #333)."""

from __future__ import annotations

import shutil
import subprocess
from pathlib import Path
from typing import Mapping

from metametro.bench.scoring.assembly.universal.cross_assembly import (
    _build_genome_index,
    locate_sequence_in_genomes,
)
from metametro.contracts.assembly import _fasta_records, gfa_to_cfa
from metametro.contracts.cross_assembly import colour_and_augment_by_assembly
from metametro.contracts.external import flye_command
from metametro.errors import ContractError
from metametro.formats.cfa.model import CfaGraph


def write_hybrid_ground_truth(
    base_graph: CfaGraph,
    evidence_seqs: Mapping[str, str],
    truth_genomes: Mapping[str, str],
    outdir: Path,
) -> tuple[Path, Path]:
    """Write ``ground_truth/node_to_genome.tsv`` and ``ground_truth/contig_to_genome.tsv`` (#297 B3)."""
    gt_dir = Path(outdir) / "ground_truth"
    gt_dir.mkdir(parents=True, exist_ok=True)
    genome_index = _build_genome_index(truth_genomes, 9)

    node_path = gt_dir / "node_to_genome.tsv"
    node_rows = ["node_id\tgenome_id\tstart\tend\tstrand\tidentity"]
    for row in base_graph.nodes:
        nid = str(row["node_id"])
        seq = base_graph.sequences.get(nid, "")
        loc = locate_sequence_in_genomes(seq, truth_genomes, genome_index=genome_index)
        if loc is None:
            node_rows.append(f"{nid}\tunmapped\t0\t0\t.\t0.000000")
        else:
            gid, start, end, strand, ident = loc
            node_rows.append(f"{nid}\t{gid}\t{start}\t{end}\t{strand}\t{ident:.6f}")
    node_path.write_text("\n".join(node_rows) + "\n", encoding="utf-8")

    contig_path = gt_dir / "contig_to_genome.tsv"
    contig_rows = ["contig_id\tgenome_id\tstart\tend\tstrand\tidentity"]
    for cid in sorted(evidence_seqs):
        loc = locate_sequence_in_genomes(evidence_seqs[cid], truth_genomes, genome_index=genome_index)
        if loc is None:
            contig_rows.append(f"{cid}\tunmapped\t0\t0\t.\t0.000000")
        else:
            gid, start, end, strand, ident = loc
            contig_rows.append(f"{cid}\t{gid}\t{start}\t{end}\t{strand}\t{ident:.6f}")
    contig_path.write_text("\n".join(contig_rows) + "\n", encoding="utf-8")
    return node_path, contig_path


def run_phage_hybrid_assemblies(
    *,
    genomes_dir: Path,
    work_dir: Path,
    total_reads: int,
    k: int = 21,
    threads: int = 4,
    flye_mode: str = "nano-raw",
) -> tuple[CfaGraph, Path, dict[str, str]]:
    """Execute ONT (Samovar + metaFlye) and Illumina (Samovar + MEGAHIT) pipelines for ``phage_species_5_hybrid`` (#297 B1)."""
    samovar_bin = shutil.which("samovar")
    flye_bin = shutil.which("flye")
    megahit_bin = shutil.which("megahit")
    minimap2_bin = shutil.which("minimap2")
    missing = [
        name
        for name, found in (
            ("samovar", samovar_bin),
            ("flye", flye_bin),
            ("megahit", megahit_bin),
            ("minimap2", minimap2_bin),
        )
        if found is None
    ]
    if missing:
        raise ContractError([f"phage_species_5_hybrid needs these programs on PATH: {', '.join(missing)}"])

    ont_dir = Path(work_dir) / "ont"
    ill_dir = Path(work_dir) / "illumina"
    ont_reads_dir = ont_dir / "reads"
    ont_flye_dir = ont_dir / "flye"
    ill_reads_dir = ill_dir / "reads"
    ill_mh_dir = ill_dir / "megahit"
    for d in (ont_reads_dir, ill_reads_dir):
        d.mkdir(parents=True, exist_ok=True)

    # 1. Simulate ONT reads and assemble with metaFlye
    ont_sim = subprocess.run(
        [
            samovar_bin,
            "generate",
            "--genomes",
            str(genomes_dir),
            "--output",
            str(ont_reads_dir),
            "--total-reads",
            str(total_reads),
            "--technology",
            "ont",
            "--seed",
            "42",
        ],
        check=False,
    )
    if ont_sim.returncode != 0:
        raise ContractError([f"samovar ONT read generation exited {ont_sim.returncode}"])
    ont_fastqs = sorted(ont_reads_dir.glob("*.fastq*"))
    if not ont_fastqs:
        raise ContractError([f"samovar ONT produced no FASTQ files in {ont_reads_dir}"])
    flye_cmd = flye_command(ont_fastqs[0], ont_flye_dir, mode=flye_mode, meta=True, threads=threads, flye=flye_bin)
    flye_res = subprocess.run(flye_cmd, check=False)
    if flye_res.returncode != 0:
        raise ContractError([f"flye exited {flye_res.returncode}"])
    gfa_path = ont_flye_dir / "graph_before_rr.gfa"
    if not gfa_path.is_file():
        gfa_path = ont_flye_dir / "assembly_graph.gfa"
    if not gfa_path.is_file():
        raise ContractError([f"flye produced neither graph_before_rr.gfa nor assembly_graph.gfa in {ont_flye_dir}"])
    base_cfa = gfa_to_cfa(gfa_path, graph_id="phage_species_5_hybrid_ont")

    # 2. Simulate Illumina PE reads and assemble with MEGAHIT
    ill_sim = subprocess.run(
        [
            samovar_bin,
            "generate",
            "--genomes",
            str(genomes_dir),
            "--output",
            str(ill_reads_dir),
            "--total-reads",
            str(total_reads),
            "--seed",
            "42",
        ],
        check=False,
    )
    if ill_sim.returncode != 0:
        raise ContractError([f"samovar Illumina read generation exited {ill_sim.returncode}"])
    r1 = sorted(ill_reads_dir.glob("*_R1*.fastq*")) or sorted(ill_reads_dir.glob("*_1.fastq*"))
    r2 = sorted(ill_reads_dir.glob("*_R2*.fastq*")) or sorted(ill_reads_dir.glob("*_2.fastq*"))
    if not r1 or not r2:
        raise ContractError([f"samovar Illumina produced no paired FASTQ files in {ill_reads_dir}"])
    mh_res = subprocess.run(
        [
            megahit_bin,
            "-1",
            str(r1[0]),
            "-2",
            str(r2[0]),
            "--k-list",
            str(k),
            "-t",
            str(threads),
            "-o",
            str(ill_mh_dir),
        ],
        check=False,
    )
    if mh_res.returncode != 0:
        raise ContractError([f"megahit exited {mh_res.returncode}"])
    contigs_fa = ill_mh_dir / "final.contigs.fa"
    if not contigs_fa.is_file():
        raise ContractError([f"megahit did not produce final.contigs.fa in {ill_mh_dir}"])

    # 3. Load truth genomes from genomes_dir
    truth_genomes: dict[str, str] = {}
    for fa in sorted(Path(genomes_dir).glob("*.f*a")):
        for name, seq in _fasta_records(fa):
            truth_genomes[name] = seq.upper()
    return base_cfa, contigs_fa, truth_genomes


def build_hybrid_pair(
    base_cfa: CfaGraph,
    evidence_fasta: Path,
    *,
    work_dir: Path,
    backend: str = "minimap2",
) -> tuple[CfaGraph, CfaGraph]:
    """Produce both the coloured base ONT CFA and the augmented CFA (#333 B2)."""
    res = colour_and_augment_by_assembly(
        base_cfa,
        evidence_fasta,
        backend=backend,
        work_dir=work_dir,
    )
    return res.coloured, res.augmented
