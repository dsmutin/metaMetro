"""Contract 1 and Contract 2: reads, then an assembly graph.

The in-process builders are the deterministic mock. Samovar ISS and MEGAHIT
are the external baselines; their command lines live in ``external.py``.
"""

from __future__ import annotations

import math
import re
from pathlib import Path

from metametro.errors import ContractError
from metametro.formats.cfa.model import CfaGraph
from metametro.tables import read_tsv, write_tsv

_COMPLEMENT = str.maketrans("ACGTN", "TGCAN")
_FASTG_ID = re.compile(r"ID_(\d+)$")
_FASTG_COV = re.compile(r"_cov_([0-9.]+)")


def _fasta_records(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    current: str | None = None
    chunks: list[str] = []
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if line == "":
            continue
        if line.startswith(">"):
            if current is not None:
                records.append((current, "".join(chunks).upper()))
            token = line[1:].split()[0]
            current = token
            chunks = []
            continue
        chunks.append(line)
    if current is not None:
        records.append((current, "".join(chunks).upper()))
    return records


def load_genomes(genome_dir: str | Path) -> dict[str, str]:
    """Load nucleotide FASTA records. The record id is the genome id."""
    root = Path(genome_dir)
    genomes: dict[str, str] = {}
    files = sorted(path for path in root.iterdir() if path.suffix.lower() in {".fna", ".fa", ".fasta"})
    if not files:
        raise ContractError([f"no genome FASTA files in {root}"])
    for path in files:
        for genome_id, sequence in _fasta_records(path):
            if genome_id in genomes:
                raise ContractError([f"duplicate genome_id: {genome_id}"])
            if sequence == "" or any(base not in "ACGTN" for base in sequence):
                raise ContractError([f"malformed genome sequence: {genome_id}"])
            genomes[genome_id] = sequence
    return genomes


def simulate_metagenome(
    genomes: dict[str, str],
    abundances: list[tuple[str, str, int]],
    out_dir: str | Path,
    *,
    read_length: int = 16,
    seed: int = 1,
    library_id: str = "lib_1",
    technology: str = "synthetic",
) -> dict[str, Path]:
    """Write FASTQ, metadata, and ground truth for a tiny metagenome.

    ``abundances`` is a list of ``(sample_id, genome_id, n_reads)``. Start
    positions are a deterministic function of ``seed`` and the read index.
    A read that cannot be tied to one genome is not emitted by this builder.
    ``library_id`` and ``technology`` are written as explicit columns in
    ``metadata.tsv`` (#1361); ``ground_truth/read_to_genome.tsv`` keeps its
    4-column scoring schema so existing ``gold_sha256`` digests do not shift.
    """
    if read_length <= 0:
        raise ContractError(["read_length must be positive"])
    if not library_id or not library_id.strip():
        raise ContractError(["library_id must be non-empty"])
    if not technology or not technology.strip():
        raise ContractError(["technology must be non-empty"])
    root = Path(out_dir)
    (root / "ground_truth").mkdir(parents=True, exist_ok=True)
    fastq_lines: list[str] = []
    meta_rows: list[dict[str, str]] = []
    truth_rows: list[dict[str, str]] = []
    for sample_id, genome_id, n_reads in abundances:
        if genome_id not in genomes:
            raise ContractError([f"unknown genome_id: {genome_id}"])
        sequence = genomes[genome_id]
        if len(sequence) < read_length:
            raise ContractError([f"genome {genome_id} is shorter than read_length"])
        span = len(sequence) - read_length + 1
        for index in range(n_reads):
            start = (seed + index * 3 + sum(ord(char) for char in genome_id)) % span
            read = sequence[start : start + read_length]
            read_id = f"{sample_id}_{genome_id}_{index:04d}"
            fastq_lines.extend([f"@{read_id}", read, "+", "I" * read_length])
            meta_rows.append(
                {
                    "read_id": read_id,
                    "sample_id": sample_id,
                    "library_id": library_id,
                    "technology": technology,
                    "genome_id": genome_id,
                    "ambiguous": "no",
                }
            )
            truth_rows.append(
                {
                    "read_id": read_id,
                    "sample_id": sample_id,
                    "genome_id": genome_id,
                    "ambiguous": "no",
                }
            )
    fastq_path = root / "reads.fastq"
    fastq_path.write_text("\n".join(fastq_lines) + "\n", encoding="utf-8")
    meta_path = root / "metadata.tsv"
    write_tsv(
        meta_path,
        ["read_id", "sample_id", "library_id", "technology", "genome_id", "ambiguous"],
        meta_rows,
    )
    truth_path = root / "ground_truth" / "read_to_genome.tsv"
    write_tsv(truth_path, ["read_id", "sample_id", "genome_id", "ambiguous"], truth_rows)
    return {"reads": fastq_path, "metadata": meta_path, "ground_truth": truth_path}


def load_read_metadata(path: str | Path) -> list[dict[str, str]]:
    """Read ``reads/metadata.tsv`` with backwards compatibility for legacy 4-column tables (#1361).

    Legacy tables without ``library_id`` or ``technology`` columns load cleanly
    with empty strings for those fields. Every ``read_id`` must be non-empty
    and unique within the table (#1367).
    """
    headers, rows = read_tsv(Path(path))
    required = ("read_id", "sample_id", "genome_id", "ambiguous")
    missing = [col for col in required if col not in headers]
    if missing:
        raise ContractError([f"{path} is missing required metadata columns: {', '.join(missing)}"])
    seen_read_ids: set[str] = set()
    result: list[dict[str, str]] = []
    for row in rows:
        read_id = row.get("read_id", "").strip()
        if not read_id:
            raise ContractError([f"{path} contains an empty read_id"])
        if read_id in seen_read_ids:
            raise ContractError([f"{path} contains duplicate read_id: {read_id}"])
        seen_read_ids.add(read_id)
        entry = dict(row)
        entry["read_id"] = read_id
        entry["library_id"] = row.get("library_id", "").strip()
        entry["technology"] = row.get("technology", "").strip()
        result.append(entry)
    return result


def _mate_info(header: str) -> tuple[str, int | None]:
    """Return ``(fragment_id, mate_number)`` parsed from a FASTQ ``@`` header line."""
    body = header[1:].strip()
    parts = body.split(None, 1)
    if not parts:
        return ("", None)
    token = parts[0]
    comment = parts[1] if len(parts) > 1 else ""
    if token.endswith("/1"):
        return (token[:-2], 1)
    if token.endswith("/2"):
        return (token[:-2], 2)
    if comment.startswith("1:"):
        return (token, 1)
    if comment.startswith("2:"):
        return (token, 2)
    return (token, None)


def _looks_interleaved(headers: list[str]) -> bool:
    """Detect interleaved paired-end FASTQ records from their ``@`` headers."""
    if len(headers) < 2:
        return False
    parsed = [_mate_info(header) for header in headers]
    for idx in range(0, len(parsed) - 1, 2):
        (base1, mate1), (base2, mate2) = parsed[idx], parsed[idx + 1]
        if base1 and base1 == base2 and mate1 == 1 and mate2 == 2:
            return True
    if len(parsed) % 2 == 0 and all(
        base1 and base1 == base2 and mate1 is None and mate2 is None
        for (base1, mate1), (base2, mate2) in zip(parsed[0::2], parsed[1::2])
    ):
        return True
    return False


def _read_fastq_raw(path: Path) -> list[tuple[str, str, str, str]]:
    lines = [line.strip() for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]
    if len(lines) % 4 != 0:
        raise ContractError([f"malformed FASTQ: {path}"])
    raw_records: list[tuple[str, str, str, str]] = []
    for offset in range(0, len(lines), 4):
        header, seq, plus, qual = lines[offset : offset + 4]
        if not header.startswith("@") or not plus.startswith("+"):
            raise ContractError([f"malformed FASTQ record in {path}"])
        if not header[1:].strip():
            raise ContractError([f"malformed FASTQ record in {path}"])
        raw_records.append((header, seq, plus, qual))
    return raw_records


def deinterleave_fastq(
    path: str | Path,
    r1_out: str | Path,
    r2_out: str | Path,
) -> tuple[Path, Path]:
    """Normalize an interleaved paired-end FASTQ into separate R1 and R2 files (#1367).

    Validates that the input has an even number of 4-line FASTQ records, that
    every adjacent pair shares the same base fragment id (with ``/1``+``/2``,
    Illumina ``1:``+``2:`` comments, or identical bare ids), and that fragment
    ids are unique across pairs.
    """
    src = Path(path)
    out1 = Path(r1_out)
    out2 = Path(r2_out)
    if out1.resolve() == out2.resolve():
        raise ContractError(["r1_out and r2_out must be distinct paths"])
    raw = _read_fastq_raw(src)
    if not raw:
        raise ContractError([f"empty interleaved FASTQ: {src}"])
    if len(raw) % 2 != 0:
        raise ContractError([f"interleaved FASTQ must have an even number of records: {src}"])

    r1_lines: list[str] = []
    r2_lines: list[str] = []
    seen_fragments: set[str] = set()
    for idx in range(0, len(raw), 2):
        rec1 = raw[idx]
        rec2 = raw[idx + 1]
        base1, mate1 = _mate_info(rec1[0])
        base2, mate2 = _mate_info(rec2[0])
        if not base1 or base1 != base2:
            raise ContractError(
                [f"interleaved FASTQ mate pair mismatch at record {idx // 2 + 1}: {rec1[0]} vs {rec2[0]}"]
            )
        if (mate1 is not None or mate2 is not None) and (mate1 != 1 or mate2 != 2):
            raise ContractError(
                [f"interleaved FASTQ expected mate 1 then mate 2 at record {idx // 2 + 1}: {rec1[0]} vs {rec2[0]}"]
            )
        if base1 in seen_fragments:
            raise ContractError([f"interleaved FASTQ contains duplicate fragment id: {base1}"])
        seen_fragments.add(base1)
        r1_lines.extend(rec1)
        r2_lines.extend(rec2)

    out1.parent.mkdir(parents=True, exist_ok=True)
    out2.parent.mkdir(parents=True, exist_ok=True)
    out1.write_text("\n".join(r1_lines) + "\n", encoding="utf-8")
    out2.write_text("\n".join(r2_lines) + "\n", encoding="utf-8")
    return out1, out2


def read_fastq(path: str | Path, *, allow_interleaved: bool = False) -> list[tuple[str, str]]:
    """Return ``(read_id, sequence)`` records from a FASTQ file.

    Interleaved paired-end FASTQ files are rejected by default (#1367);
    normalize them to R1/R2 with :func:`deinterleave_fastq` before passing them
    to downstream contracts, or set ``allow_interleaved=True`` explicitly.
    """
    src = Path(path)
    raw = _read_fastq_raw(src)
    if not allow_interleaved and _looks_interleaved([rec[0] for rec in raw]):
        raise ContractError(
            [
                f"interleaved FASTQ is not supported directly: {src}; "
                "normalize to R1/R2 with deinterleave_fastq first"
            ]
        )
    return [(header[1:].split()[0], seq.upper()) for header, seq, _, _ in raw]


def dbg_from_sequences(
    sequences: list[tuple[str, str]],
    *,
    k: int,
    graph_id: str,
) -> CfaGraph:
    """Build a de Bruijn CFA from sequences. Node sequence is the k-mer."""
    if k <= 0:
        raise ContractError(["k must be > 0"])
    edges: set[tuple[str, str]] = set()
    seen: set[str] = set()
    for _, sequence in sequences:
        if any(base not in "ACGTN" for base in sequence):
            raise ContractError(["malformed sequence in graph construction"])
        if len(sequence) < k:
            continue
        kmers = [sequence[index : index + k] for index in range(len(sequence) - k + 1)]
        for kmer in kmers:
            seen.add(kmer)
        for left, right in zip(kmers, kmers[1:]):
            edges.add((left, right))
    ordered = sorted(seen)
    id_of = {kmer: f"n{index:06d}" for index, kmer in enumerate(ordered, start=1)}
    nodes = [{"node_id": id_of[kmer]} for kmer in ordered]
    edge_rows = []
    for index, (left, right) in enumerate(sorted(edges), start=1):
        edge_rows.append(
            {
                "edge_id": f"e{index:06d}",
                "source": id_of[left],
                "target": id_of[right],
            }
        )
    return CfaGraph(
        metadata={
            "schema_version": "1.0",
            "graph_id": graph_id,
            "graph_type": "de_bruijn",
            "k": k,
            "contract": "metagenome_to_graph",
            "contract_version": "1.0",
        },
        sequences={id_of[kmer]: kmer for kmer in ordered},
        nodes=nodes,
        edges=edge_rows,
        node_header=["node_id"],
        edge_header=["edge_id", "source", "target"],
    )


def contig_overlap_graph(
    records: list[tuple[str, str]],
    *,
    k: int,
    graph_id: str,
) -> CfaGraph:
    """One node per contig. An edge exists when the (k-1)-mer overlap is exact.

    This is the MEGAHIT baseline graph when expanding every contig into k-mers
    would be larger than the pure-Python compactor should materialize. Node
    sequence is the full contig, so sequence is not reduced to a k-mer.
    """
    if k <= 1:
        raise ContractError(["k must be > 1"])
    if not records:
        raise ContractError(["contig overlap graph requires at least one contig"])
    nodes = []
    sequences = {}
    for index, (name, sequence) in enumerate(records, start=1):
        if any(base not in "ACGTN" for base in sequence):
            raise ContractError([f"malformed contig sequence: {name}"])
        if len(sequence) < k:
            raise ContractError([f"contig {name} is shorter than k"])
        node_id = f"n{index:06d}"
        nodes.append({"node_id": node_id})
        sequences[node_id] = sequence
    overlap = k - 1
    edge_rows = []
    order = [row["node_id"] for row in nodes]
    edge_index = 1
    for source in order:
        for target in order:
            if source == target:
                continue
            if sequences[source][-overlap:] == sequences[target][:overlap]:
                edge_rows.append(
                    {
                        "edge_id": f"e{edge_index:06d}",
                        "source": source,
                        "target": target,
                    }
                )
                edge_index += 1
    return CfaGraph(
        metadata={
            "schema_version": "1.0",
            "graph_id": graph_id,
            "graph_type": "de_bruijn",
            "k": k,
            "contract": "metagenome_to_graph",
            "contract_version": "1.0",
            "source": {"format": "contig_overlap", "k": k},
        },
        sequences=sequences,
        nodes=nodes,
        edges=edge_rows,
        node_header=["node_id"],
        edge_header=["edge_id", "source", "target"],
    )


def _reverse_complement(sequence: str) -> str:
    return sequence.translate(_COMPLEMENT)[::-1]


def _fastg_endpoint(token: str) -> tuple[str, str, str]:
    """Return ``(node_id, strand, coverage)`` for one FASTG header token."""
    token = token.strip()
    reverse = token.endswith("'")
    if reverse:
        token = token[:-1]
    match = _FASTG_ID.search(token)
    if match is None:
        raise ContractError([f"FASTG record has no ID_ field: {token}"])
    coverage = _FASTG_COV.search(token)
    return f"n{int(match.group(1)):06d}", "-" if reverse else "+", coverage.group(1) if coverage else "0"


def _fastg_records(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    header: str | None = None
    chunks: list[str] = []
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if line == "":
            continue
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(chunks).upper()))
            header = line[1:].strip().rstrip(";")
            chunks = []
            continue
        chunks.append(line)
    if header is not None:
        records.append((header, "".join(chunks).upper()))
    if not records:
        raise ContractError([f"no FASTG records in {path}"])
    return records


def fastg_to_cfa(fastg_path: str | Path, *, k: int, graph_id: str) -> CfaGraph:
    """Load a MEGAHIT intermediate assembly graph from ``contig2fastg`` output.

    Each contig is stored once, as the forward sequence. A trailing ``'`` on a
    header or neighbor is the reverse strand and becomes the edge orientation.
    MEGAHIT writes edges that overlap by the assembly ``k`` (the shared k-mer).
    The CFA de Bruijn parameter is therefore ``k + 1``, so the contract overlap
    of ``k_cfa - 1`` is that same k-mer and compaction does not duplicate a base.
    """
    if k < 1:
        raise ContractError(["k must be > 0"])
    records = _fastg_records(Path(fastg_path))
    sequences: dict[str, str] = {}
    coverage: dict[str, str] = {}
    edges: list[tuple[str, str, str]] = []
    for header, sequence in records:
        if ":" in header:
            left, right = header.split(":", 1)
            neighbors = [piece for piece in right.split(",") if piece]
        else:
            left, neighbors = header, []
        source_id, source_strand, source_coverage = _fastg_endpoint(left)
        if any(base not in "ACGTN" for base in sequence):
            raise ContractError([f"malformed FASTG sequence: {source_id}"])
        forward = sequence if source_strand == "+" else _reverse_complement(sequence)
        if source_id in sequences and sequences[source_id] != forward:
            raise ContractError([f"FASTG reverse complement disagrees for {source_id}"])
        sequences[source_id] = forward
        if source_strand == "+":
            coverage[source_id] = source_coverage
        else:
            coverage.setdefault(source_id, source_coverage)
        for neighbor in neighbors:
            target_id, target_strand, _ = _fastg_endpoint(neighbor)
            edges.append((source_id, target_id, source_strand + target_strand))

    endpoints = {source for source, _, _ in edges} | {target for _, target, _ in edges}
    missing = sorted(endpoints - set(sequences))
    if missing:
        raise ContractError([f"FASTG edge endpoint has no sequence: {node_id}" for node_id in missing])
    cfa_k = k + 1
    short = [node_id for node_id, sequence in sequences.items() if len(sequence) < cfa_k]
    if short:
        raise ContractError(
            [f"node {node_id} is shorter than the FASTG overlap k+1={cfa_k}" for node_id in short]
        )
    overlap = k
    unique_edges = sorted(set(edges))

    def _strand(node_id: str, strand: str) -> str:
        sequence = sequences[node_id]
        return _reverse_complement(sequence) if strand == "-" else sequence

    for source_id, target_id, orientation in unique_edges:
        left = _strand(source_id, orientation[0])
        right = _strand(target_id, orientation[1])
        if left[-overlap:] != right[:overlap]:
            raise ContractError(
                [f"FASTG edge {source_id}->{target_id} {orientation} does not overlap by assembly k={k}"]
            )
    node_ids = sorted(sequences)
    return CfaGraph(
        metadata={
            "schema_version": "1.0",
            "graph_id": graph_id,
            "graph_type": "de_bruijn",
            "k": cfa_k,
            "contract": "metagenome_to_graph",
            "contract_version": "1.0",
            "features": {
                "node": {"coverage": "float"},
                "edge": {"orientation": "orientation"},
            },
            "source": {"format": "megahit_fastg", "assembly_k": k, "k": cfa_k},
        },
        sequences=sequences,
        nodes=[{"node_id": node_id, "coverage": coverage.get(node_id, "0")} for node_id in node_ids],
        edges=[
            {
                "edge_id": f"e{index:06d}",
                "source": source_id,
                "target": target_id,
                "orientation": orientation,
            }
            for index, (source_id, target_id, orientation) in enumerate(unique_edges, start=1)
        ],
        node_header=["node_id", "coverage"],
        edge_header=["edge_id", "source", "target", "orientation"],
    )


def _edge_orientation(row: dict[str, str]) -> str:
    orientation = row.get("orientation") or "++"
    if orientation not in {"++", "+-", "-+", "--"}:
        return "++"
    return orientation


def strand_junction_counts(edges: list[dict[str, str]]) -> dict[str, int]:
    """Count nodes with two or more edges on the same strand.

    FASTG stores both strands, so a linear contig has one forward link and one
    reverse link. Those are not a branch. A branch is two outs that leave on
    the same strand; a join is two ins that arrive on the same strand.
    """
    outgoing: dict[tuple[str, str], int] = {}
    incoming: dict[tuple[str, str], int] = {}
    for row in edges:
        orientation = _edge_orientation(row)
        outgoing[(row["source"], orientation[0])] = outgoing.get((row["source"], orientation[0]), 0) + 1
        incoming[(row["target"], orientation[1])] = incoming.get((row["target"], orientation[1]), 0) + 1
    return {
        "branch_nodes": len({node for (node, _), count in outgoing.items() if count >= 2}),
        "join_nodes": len({node for (node, _), count in incoming.items() if count >= 2}),
    }


def directed_bubble_sources(edges: list[dict[str, str]], *, max_depth: int = 4) -> list[str]:
    """Sources of two same-strand paths that meet again within ``max_depth`` edges.

    A step follows the arrival strand: an edge ``+-`` arrives on ``-``, so the
    next step must leave on ``-``. A branch that does not reconverge is not a bubble.
    """
    if max_depth < 1:
        raise ContractError(["bubble depth must be >= 1"])
    outgoing: dict[str, list[tuple[str, str, str]]] = {}
    for row in edges:
        orientation = _edge_orientation(row)
        outgoing.setdefault(row["source"], []).append((row["target"], orientation[0], orientation[1]))
    found: list[str] = []
    for source, departures in outgoing.items():
        by_strand: dict[str, list[tuple[str, str]]] = {}
        for target, source_strand, target_strand in departures:
            by_strand.setdefault(source_strand, []).append((target, target_strand))
        for starts in by_strand.values():
            unique = list(dict.fromkeys(starts))
            if len(unique) < 2:
                continue
            entered: list[set[str]] = []
            for start, arrival in unique:
                meeting: set[str] = set()
                seen: set[tuple[str, str]] = set()
                frontier = [(start, arrival)]
                for _ in range(max_depth):
                    nxt: list[tuple[str, str]] = []
                    for node, depart_strand in frontier:
                        key = (node, depart_strand)
                        if key in seen:
                            continue
                        seen.add(key)
                        for nxt_target, src_strand, nxt_arrival in outgoing.get(node, []):
                            if src_strand == depart_strand:
                                meeting.add(nxt_target)
                                nxt.append((nxt_target, nxt_arrival))
                    frontier = nxt
                entered.append(meeting)
            starts = {node for node, _ in unique}
            reconverge = False
            for left in range(len(entered)):
                for right in range(left + 1, len(entered)):
                    shared = entered[left] & entered[right]
                    crossed = (entered[left] & {unique[right][0]}) | (entered[right] & {unique[left][0]})
                    if shared - starts or crossed:
                        reconverge = True
            if reconverge:
                found.append(source)
                break
    return sorted(found)


_GFA_OVERLAP = re.compile(r"^(\d+)M$")


def gfa_to_cfa(gfa_path: str | Path, *, graph_id: str, graph_type: str = "repeat") -> CfaGraph:
    """Load a GFA1 assembly graph (Flye repeat graph) as CFA.

    One node per ``S`` segment and one edge per ``L`` link. A CIGAR of ``NM``
    is stored as an integer edge ``overlap`` so compaction can use it.
    ``graph_type`` is kept as given (``repeat`` by default). This loader does
    not invent a de Bruijn ``k``.
    """
    if not str(graph_type).strip():
        raise ContractError(["gfa_to_cfa requires graph_type"])
    path = Path(gfa_path)
    if not path.is_file() or path.stat().st_size == 0:
        raise ContractError([f"GFA is missing or empty: {path}"])
    sequences: dict[str, str] = {}
    order: list[str] = []
    coverages: dict[str, str] = {}
    coverage_units: set[str] = set()
    links: list[tuple[str, str, str, str]] = []
    for line_number, raw in enumerate(path.read_text(encoding="utf-8").splitlines(), start=1):
        line = raw.strip()
        if line == "" or line.startswith("#"):
            continue
        fields = line.split("\t")
        kind = fields[0]
        if kind in {"H", "P", "W", "C"}:
            continue
        if kind == "S":
            if len(fields) < 3 or fields[1] == "" or fields[2] in {"", "*"}:
                raise ContractError([f"GFA segment on line {line_number} has no sequence"])
            node_id = fields[1]
            sequence = fields[2].upper()
            if any(base not in "ACGTN" for base in sequence):
                raise ContractError([f"malformed GFA sequence: {node_id}"])
            if node_id in sequences:
                raise ContractError([f"duplicate GFA segment: {node_id}"])
            dp_val: str | None = None
            kc_val: str | None = None
            for tag in fields[3:]:
                parts = tag.split(":", 2)
                if len(parts) != 3:
                    continue
                tname, ttype, tval = parts
                if tname in {"dp", "KC"} and ttype in {"i", "f"}:
                    try:
                        parsed_num = int(tval) if ttype == "i" else float(tval)
                    except ValueError as exc:
                        raise ContractError([f"malformed GFA {tname} tag on line {line_number}: {tag}"]) from exc
                    if not math.isfinite(parsed_num) or parsed_num < 0:
                        raise ContractError([f"GFA {tname} tag must be finite and >= 0 on line {line_number}: {tag}"])
                    if tname == "dp":
                        dp_val = tval
                    else:
                        kc_val = tval
            if dp_val is not None:
                coverages[node_id] = dp_val
                coverage_units.add("depth")
            elif kc_val is not None:
                coverages[node_id] = kc_val
                coverage_units.add("kmer_count")
            sequences[node_id] = sequence
            order.append(node_id)
            continue
        if kind == "L":
            if len(fields) < 6:
                raise ContractError([f"GFA link on line {line_number} is incomplete"])
            source, source_strand, target, target_strand, cigar = fields[1:6]
            orientation = source_strand + target_strand
            if orientation not in {"++", "+-", "-+", "--"}:
                raise ContractError([f"GFA link on line {line_number} has orientation {orientation!r}"])
            match = _GFA_OVERLAP.fullmatch(cigar)
            if match is None:
                raise ContractError([f"GFA link on line {line_number} has unsupported overlap {cigar!r}"])
            links.append((source, target, orientation, match.group(1)))
            continue
        raise ContractError([f"unsupported GFA record on line {line_number}: {kind}"])
    if not order:
        raise ContractError([f"GFA has no segments: {path}"])
    missing = sorted({node for link in links for node in link[:2]} - set(sequences))
    if missing:
        raise ContractError([f"GFA link names a missing segment: {node}" for node in missing])
    if len(coverage_units) > 1:
        raise ContractError(["GFA mixes dp (depth) and KC (kmer_count) coverage tags across segments without a common unit"])
    node_features: dict[str, str] = {"coverage": "float"} if coverages else {}
    source_meta: dict[str, object] = {"format": "gfa", "graph_type": graph_type}
    if coverage_units:
        source_meta["coverage_unit"] = next(iter(coverage_units))
    node_header = ["node_id", "coverage"] if coverages else ["node_id"]
    nodes = (
        [{"node_id": node_id, "coverage": coverages.get(node_id, "0")} for node_id in order]
        if coverages
        else [{"node_id": node_id} for node_id in order]
    )
    return CfaGraph(
        metadata={
            "schema_version": "1.0",
            "graph_id": graph_id,
            "graph_type": graph_type,
            "contract": "metagenome_to_graph",
            "contract_version": "1.0",
            "features": {"node": node_features, "edge": {"orientation": "orientation", "overlap": "int"}},
            "source": source_meta,
        },
        sequences=sequences,
        nodes=nodes,
        edges=[
            {
                "edge_id": f"e{index:06d}",
                "source": source,
                "target": target,
                "orientation": orientation,
                "overlap": overlap,
            }
            for index, (source, target, orientation, overlap) in enumerate(links, start=1)
        ],
        node_header=node_header,
        edge_header=["edge_id", "source", "target", "orientation", "overlap"],
    )


def contigs_to_dbg(contig_fasta: str | Path, *, k: int, graph_id: str) -> CfaGraph:
    """Contract 2 baseline for MEGAHIT contigs: a de Bruijn graph at ``k``."""
    records = _fasta_records(Path(contig_fasta))
    if not records:
        raise ContractError([f"no contigs in {contig_fasta}"])
    graph = dbg_from_sequences(records, k=k, graph_id=graph_id)
    graph.metadata["source"] = {"format": "megahit_contigs", "k": k}
    return graph
