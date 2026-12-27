"""Hybrid ONT (metaFlye) + Illumina (MEGAHIT) benchmark builder and ground-truth writer (#297, #333)."""

from __future__ import annotations

import re
import shutil
import subprocess
from pathlib import Path
from typing import Mapping

from metametro.bench.scoring.assembly.universal.cross_assembly import (
    _build_genome_index,
    locate_sequence_in_genomes,
)
from metametro.contracts.assembly import _fasta_records, fastg_to_cfa, gfa_to_cfa
from metametro.contracts.cross_assembly import colour_and_augment_by_assembly
from metametro.contracts.external import contig2fastg_command, flye_command
from metametro.errors import ContractError
from metametro.formats.cfa.model import CfaGraph

_K_HEADER = re.compile(r"^k(\d+)_")
_TAXID_HEADER = re.compile(r"taxid:\d+", re.IGNORECASE)


def write_hybrid_ground_truth(
    base_graph: CfaGraph,
    evidence_seqs: Mapping[str, str],
    truth_genomes: Mapping[str, str],
    outdir: Path,
) -> tuple[Path, Path]:
    """Write ground_truth/node_to_genome.tsv and ground_truth/contig_to_genome.tsv (#297 B3)."""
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


def samovar_generate_argv(
    samovar: str,
    genome_dir: Path,
    output_dir: Path,
    *,
    total_reads: int,
    reads_generator: str,
    seed: int = 42,
) -> list[str]:
    """Argv for samovar generate with the flags of the installed Samovar (#297 R2 B1).

    samovar generate --help accepts --genome_dir, --output_dir, --total_reads
    and --reads_generator (ont selects NanoSim through CAMISIM, iss is Illumina).
    """
    return [
        samovar,
        "generate",
        "--genome_dir",
        str(genome_dir),
        "--output_dir",
        str(output_dir),
        "--n_samples",
        "1",
        "--total_reads",
        str(total_reads),
        "--host_fraction",
        "0",
        "--seed",
        str(seed),
        "--reads_generator",
        reads_generator,
        "--autoimport",
        "0",
    ]


def stage_ont_genomes(genomes_dir: Path, staged_dir: Path) -> Path:
    """Copy genomes for CAMISIM ONT generation, adding the pinned taxid to headers that lack one.

    CAMISIM (--reads_generator ont) refuses a genome whose taxid it cannot resolve, and the
    pinned phage FASTA files carry plain >T1-style headers. The pinned files are not modified.
    """
    genomes_dir = Path(genomes_dir)
    staged_dir = Path(staged_dir)
    staged_dir.mkdir(parents=True, exist_ok=True)
    taxids: dict[str, int] = {}
    try:
        from metametro.bench import genomes as genomes_module

        taxids = {g.name: g.taxid for g in genomes_module.pinned_genomes("phage_species_5_hybrid")}
    except Exception:  # pragma: no cover - pins missing: stage unchanged copies
        taxids = {}
    for fa in sorted(genomes_dir.glob("*.f*a")):
        text = fa.read_text(encoding="utf-8")
        taxid = taxids.get(fa.name.split(".", 1)[0])
        lines = text.splitlines()
        if taxid is not None and lines and lines[0].startswith(">") and not _TAXID_HEADER.search(lines[0]):
            lines[0] = f"{lines[0]} taxid:{taxid}"
            text = "\n".join(lines) + "\n"
        (staged_dir / fa.name).write_text(text, encoding="utf-8")
    return staged_dir


def run_samovar_reads(argv: list[str], output_dir: Path) -> list[Path]:
    """Run samovar generate, execute the .generate/generate.sh it writes, and return initial/ FASTQ (#297 R2 B2)."""
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    gen = subprocess.run(argv, check=False)
    if gen.returncode != 0:
        raise ContractError([f"samovar generate exited {gen.returncode}: {' '.join(argv)}"])
    script = output_dir / ".generate" / "generate.sh"
    if not script.is_file():
        raise ContractError([f"samovar generate did not write {script}"])
    run = subprocess.run(["bash", str(script)], check=False, cwd=str(output_dir))
    if run.returncode != 0:
        raise ContractError([f"bash {script} exited {run.returncode}"])
    initial = output_dir / "initial"
    return sorted(p for p in initial.glob("*.fastq*") if p.is_file() and p.stat().st_size > 0)


def select_flye_base_gfa(flye_dir: Path) -> Path:
    """Prefer Flye's intermediate repeat graph 20-repeat/graph_before_rr.gfa (#297 R2 B3)."""
    flye_dir = Path(flye_dir)
    for candidate in (
        flye_dir / "20-repeat" / "graph_before_rr.gfa",
        flye_dir / "graph_before_rr.gfa",
        flye_dir / "assembly_graph.gfa",
    ):
        if candidate.is_file() and candidate.stat().st_size > 0:
            return candidate
    raise ContractError(
        [f"flye produced neither 20-repeat/graph_before_rr.gfa nor assembly_graph.gfa in {flye_dir}"]
    )


def megahit_k_from_contigs(contigs_fa: Path, default: int) -> int:
    """Parse the k-mer length from the first MEGAHIT contig header >k<N>_..."""
    for line in Path(contigs_fa).read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            match = _K_HEADER.match(line[1:].strip())
            return int(match.group(1)) if match else default
    return default


def build_megahit_evidence_graph(contigs_fa: Path, toolkit: str, *, default_k: int = 21) -> tuple[CfaGraph, Path]:
    """Export the MEGAHIT graph with megahit_toolkit contig2fastg and load it as CFA (#297 R2 B4)."""
    contigs_fa = Path(contigs_fa)
    k = megahit_k_from_contigs(contigs_fa, default_k)
    fastg = contigs_fa.with_suffix(".fastg")
    argv = contig2fastg_command(contigs_fa, k, toolkit=toolkit)
    done = subprocess.run(argv, check=False, capture_output=True, text=True)
    if done.returncode != 0:
        raise ContractError([f"megahit_toolkit contig2fastg exited {done.returncode}: {done.stderr.strip()}"])
    fastg.write_text(done.stdout, encoding="utf-8")
    if fastg.stat().st_size == 0:
        raise ContractError([f"megahit_toolkit contig2fastg wrote an empty FASTG to {fastg}"])
    return fastg_to_cfa(fastg, k=k, graph_id="phage_species_5_hybrid_megahit"), fastg


def run_phage_hybrid_assemblies(
    *,
    genomes_dir: Path,
    work_dir: Path,
    total_reads: int,
    k: int = 21,
    threads: int = 4,
    flye_mode: str = "nano-raw",
) -> tuple[CfaGraph, Path, dict[str, str], CfaGraph]:
    """Execute ONT (Samovar + metaFlye) and Illumina (Samovar + MEGAHIT) pipelines for phage_species_5_hybrid (#297).

    Returns (base_cfa, contigs_fa, truth_genomes, evidence_graph) where evidence_graph is the
    MEGAHIT assembly graph exported by contig2fastg.
    """
    tools = {name: shutil.which(name) for name in ("samovar", "flye", "megahit", "megahit_toolkit", "minimap2")}
    missing = [name for name, found in tools.items() if found is None]
    if missing:
        raise ContractError([f"phage_species_5_hybrid needs these programs on PATH: {', '.join(missing)}"])
    samovar_bin = str(tools["samovar"])
    flye_bin = str(tools["flye"])
    megahit_bin = str(tools["megahit"])
    toolkit_bin = str(tools["megahit_toolkit"])

    ont_dir = Path(work_dir) / "ont"
    ill_dir = Path(work_dir) / "illumina"
    ont_reads_dir = ont_dir / "reads"
    ont_flye_dir = ont_dir / "flye"
    ill_reads_dir = ill_dir / "reads"
    ill_mh_dir = ill_dir / "megahit"

    # 1. Simulate ONT reads and assemble with metaFlye
    ont_genomes = stage_ont_genomes(Path(genomes_dir), ont_dir / "genomes")
    ont_fastqs = run_samovar_reads(
        samovar_generate_argv(
            samovar_bin, ont_genomes, ont_reads_dir, total_reads=total_reads, reads_generator="ont"
        ),
        ont_reads_dir,
    )
    ont_r1 = [p for p in ont_fastqs if "_R2" not in p.name]
    if not ont_r1:
        raise ContractError([f"samovar ONT produced no FASTQ files in {ont_reads_dir / 'initial'}"])
    flye_cmd = flye_command(ont_r1[0], ont_flye_dir, mode=flye_mode, meta=True, threads=threads, flye=flye_bin)
    flye_res = subprocess.run(flye_cmd, check=False)
    if flye_res.returncode != 0:
        raise ContractError([f"flye exited {flye_res.returncode}"])
    gfa_path = select_flye_base_gfa(ont_flye_dir)
    base_cfa = gfa_to_cfa(gfa_path, graph_id="phage_species_5_hybrid_ont")

    # 2. Simulate Illumina PE reads and assemble with MEGAHIT
    ill_fastqs = run_samovar_reads(
        samovar_generate_argv(
            samovar_bin, Path(genomes_dir), ill_reads_dir, total_reads=total_reads, reads_generator="iss"
        ),
        ill_reads_dir,
    )
    r1 = [p for p in ill_fastqs if "_R1" in p.name or p.name.endswith("_1.fastq")]
    r2 = [p for p in ill_fastqs if "_R2" in p.name or p.name.endswith("_2.fastq")]
    if not r1 or not r2:
        raise ContractError([f"samovar Illumina produced no paired FASTQ files in {ill_reads_dir / 'initial'}"])
    mh_argv = [megahit_bin, "-1", str(r1[0]), "-2", str(r2[0]), "-t", str(threads), "-o", str(ill_mh_dir)]
    if k:
        mh_argv += ["--k-list", str(k)]
    mh_res = subprocess.run(mh_argv, check=False)
    if mh_res.returncode != 0:
        raise ContractError([f"megahit exited {mh_res.returncode}"])
    contigs_fa = ill_mh_dir / "final.contigs.fa"
    if not contigs_fa.is_file():
        raise ContractError([f"megahit did not produce final.contigs.fa in {ill_mh_dir}"])

    # 3. Export the MEGAHIT assembly graph for evidence-edge transfer (#297 R2 B4)
    evidence_graph, _fastg = build_megahit_evidence_graph(contigs_fa, toolkit_bin, default_k=k or 21)

    # 4. Load truth genomes from genomes_dir
    truth_genomes: dict[str, str] = {}
    for fa in sorted(Path(genomes_dir).glob("*.f*a")):
        for name, seq in _fasta_records(fa):
            truth_genomes[name] = seq.upper()
    return base_cfa, contigs_fa, truth_genomes, evidence_graph


def build_hybrid_pair(
    base_cfa: CfaGraph,
    evidence_fasta: Path,
    *,
    work_dir: Path,
    backend: str = "minimap2",
    evidence_graph: CfaGraph | None = None,
) -> tuple[CfaGraph, CfaGraph]:
    """Produce both the coloured base ONT CFA and the augmented CFA (#333 B2)."""
    res = colour_and_augment_by_assembly(
        base_cfa,
        evidence_fasta,
        backend=backend,
        work_dir=work_dir,
        evidence_graph=evidence_graph,
    )
    return res.coloured, res.augmented
