"""Genome-binning scores from CAMI AMBER.

``amber.py`` comes from https://github.com/CAMI-challenge/AMBER, tag
``v2.0.17-beta`` (commit ``089ea20e83811e090ab69814e033adc9fc963892``).
This module does not reimplement purity or completeness. It writes the CAMI
files and reads ``f1_score_seq`` from AMBER's ``results.tsv``.
"""

from __future__ import annotations

import csv
import os
import shutil
import subprocess
from pathlib import Path

import numpy as np

from metametro.errors import ContractError

AMBER_REPO = "https://github.com/CAMI-challenge/AMBER"
AMBER_TAG = "v2.0.17-beta"
AMBER_COMMIT = "089ea20e83811e090ab69814e033adc9fc963892"
_HEADER = "@Version:0.9.0\n@SampleID:SAMPLEID\n"


def amber_executable() -> Path:
    """Return ``amber.py`` from ``AMBER_SRC`` or from ``PATH``.

    ``AMBER_SRC`` is a checkout of ``AMBER_REPO`` at ``AMBER_TAG``. A missing
    script is an error. A substitute scorer is not used.
    """
    source = os.environ.get("AMBER_SRC")
    if source:
        path = Path(source) / "amber.py"
        if path.is_file():
            return path
        raise ContractError(
            [
                f"AMBER_SRC={source} has no amber.py. "
                f"Clone {AMBER_REPO} at {AMBER_TAG} ({AMBER_COMMIT})."
            ]
        )
    found = shutil.which("amber.py")
    if found:
        return Path(found)
    raise ContractError(
        [
            "amber.py is not on PATH and AMBER_SRC is unset. "
            f"Clone {AMBER_REPO} at {AMBER_TAG} ({AMBER_COMMIT}) and set AMBER_SRC."
        ]
    )


def amber_command(gold: Path, bins: Path, output: Path, *, label: str = "metametro") -> list[str]:
    """Argv for one AMBER genome-binning run."""
    return [
        str(amber_executable()),
        "-g",
        str(gold),
        "-l",
        label,
        "-o",
        str(output),
        "--silent",
        str(bins),
    ]


def write_binning_tsv(path: Path, sequence_ids: list[str], bin_ids: np.ndarray) -> None:
    """Write a CAMI binning file: one predicted bin id per sequence."""
    if len(sequence_ids) != len(bin_ids):
        raise ContractError([f"{len(sequence_ids)} sequence ids and {len(bin_ids)} bin ids"])
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = [_HEADER, "@@SEQUENCEID\tBINID\n"]
    for sequence_id, bin_id in zip(sequence_ids, bin_ids):
        lines.append(f"{sequence_id}\t{int(bin_id)}\n")
    path.write_text("".join(lines), encoding="utf-8")


def write_gold_tsv(path: Path, gold: dict[str, tuple[str, int]], sequence_ids: list[str]) -> None:
    """Write the CAMI gold file for ``sequence_ids``, in that order."""
    missing = [sequence_id for sequence_id in sequence_ids if sequence_id not in gold]
    if missing:
        sample = ", ".join(missing[:5])
        raise ContractError([f"{len(missing)} sequences are absent from the gold standard, including {sample}"])
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = [_HEADER, "@@SEQUENCEID\tBINID\tLENGTH\n"]
    for sequence_id in sequence_ids:
        genome, length = gold[sequence_id]
        if length <= 0:
            raise ContractError([f"{sequence_id} has length {length}"])
        lines.append(f"{sequence_id}\t{genome}\t{length}\n")
    path.write_text("".join(lines), encoding="utf-8")


def score_bins(
    sequence_ids: list[str],
    bin_ids: np.ndarray,
    gold: dict[str, tuple[str, int]],
    work: Path,
    *,
    label: str = "metametro",
) -> dict[str, float]:
    """Run ``amber.py`` and return sequence-level precision, recall, and F1."""
    work = Path(work)
    work.mkdir(parents=True, exist_ok=True)
    bins = work / "bins.tsv"
    gold_path = work / "gold_standard_genome.tsv"
    write_binning_tsv(bins, sequence_ids, bin_ids)
    write_gold_tsv(gold_path, gold, sequence_ids)
    out = work / "amber"
    out.mkdir(parents=True, exist_ok=True)
    argv = amber_command(gold_path, bins, out, label=label)
    env = os.environ.copy()
    env["MPLBACKEND"] = "Agg"
    done = subprocess.run(argv, capture_output=True, text=True, env=env, check=False)
    results = out / "results.tsv"
    if not results.is_file():
        detail = (done.stderr or done.stdout or "").strip()
        raise ContractError([f"amber.py wrote no results.tsv (exit {done.returncode}). {detail}"])
    return read_amber_results(results)


def read_amber_results(path: Path) -> dict[str, float]:
    """Read ``f1_score_seq`` and the matching precision and recall."""
    with Path(path).open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    tools = [row for row in rows if "gold" not in str(row.get("Tool", "")).lower()]
    if len(tools) != 1:
        raise ContractError([f"{path} has {len(tools)} tool rows"])
    row = tools[0]
    required = ("f1_score_seq", "precision_avg_seq", "recall_avg_seq")
    missing = [name for name in required if name not in row]
    if missing:
        raise ContractError([f"{path} is missing {', '.join(missing)}"])
    return {
        "amber_f1": float(row["f1_score_seq"]),
        "amber_ap": float(row["precision_avg_seq"]),
        "amber_ar": float(row["recall_avg_seq"]),
    }


def _find_read_to_genome(bench_dir: Path) -> Path:
    candidates = [
        bench_dir / "ground_truth" / "read_to_genome.tsv",
        bench_dir / "reads" / "ground_truth" / "read_to_genome.tsv",
    ]
    for path in candidates:
        if path.is_file():
            return path
    raise ContractError([f"{bench_dir} has no ground_truth/read_to_genome.tsv"])


def _read_fastq_sequences(path: Path) -> list[tuple[str, str]]:
    if not path.is_file():
        raise ContractError([f"FASTQ file not found: {path}"])
    lines = path.read_text(encoding="utf-8").splitlines()
    if len(lines) % 4 != 0:
        raise ContractError([f"Malformed FASTQ (line count {len(lines)} not divisible by 4): {path}"])
    records: list[tuple[str, str]] = []
    for idx in range(0, len(lines), 4):
        header = lines[idx].strip()
        if not header.startswith("@"):
            raise ContractError([f"Malformed FASTQ header at line {idx + 1}: {header!r}"])
        read_id = header[1:].split()[0]
        seq = lines[idx + 1].strip().upper()
        records.append((read_id, seq))
    return records


def gold_from_bench(bench_dir: Path) -> tuple[list[str], dict[str, tuple[str, int]]]:
    """Build CAMI gold mapping ``{unitig_id: (genome_id, length)}`` from a bench's ``ground_truth/``.

    Maps unambiguous reads in ``ground_truth/read_to_genome.tsv`` and
    ``reads/reads.fastq`` to CDBG unitigs by k-mer majority vote (tie-broken
    deterministically by sorted ``genome_id``).
    """
    from collections import Counter

    from metametro import load_cdbg

    bench = Path(bench_dir)
    cdbg_dir = bench / "cdbg"
    if not cdbg_dir.is_dir():
        raise ContractError([f"{bench} has no cdbg/ directory"])
    cdbg = load_cdbg(cdbg_dir)
    k = cdbg.k
    if not k or k <= 0:
        raise ContractError([f"{cdbg_dir} has invalid k={k!r}"])

    r2g_path = _find_read_to_genome(bench)
    read_to_genome: dict[str, str] = {}
    with r2g_path.open("r", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row.get("ambiguous", "no").strip().lower() == "yes":
                continue
            read_id = row.get("read_id", "").strip()
            genome_id = row.get("genome_id", "").strip()
            if read_id and genome_id:
                read_to_genome[read_id] = genome_id

    fastq_path = bench / "reads" / "reads.fastq"
    kmer_votes: dict[str, Counter[str]] = {}
    for read_id, seq in _read_fastq_sequences(fastq_path):
        genome_id = read_to_genome.get(read_id)
        if not genome_id:
            continue
        for pos in range(len(seq) - k + 1):
            kmer = seq[pos : pos + k]
            bucket = kmer_votes.get(kmer)
            if bucket is None:
                bucket = Counter()
                kmer_votes[kmer] = bucket
            bucket[genome_id] += 1

    sequence_ids: list[str] = []
    gold: dict[str, tuple[str, int]] = {}
    for unitig in cdbg.unitigs:
        votes: Counter[str] = Counter()
        seq = unitig.sequence.upper()
        for pos in range(len(seq) - k + 1):
            bucket = kmer_votes.get(seq[pos : pos + k])
            if bucket:
                votes.update(bucket)
        if not votes:
            raise ContractError([f"Unitig {unitig.unitig_id} has no matching reads in {r2g_path}"])
        best_genome = min(votes.items(), key=lambda item: (-item[1], item[0]))[0]
        sequence_ids.append(unitig.unitig_id)
        gold[unitig.unitig_id] = (best_genome, len(unitig.sequence))
    return sequence_ids, gold


def bins_from_cdbg_namespace(bench_dir: Path, namespace: str = "composition") -> tuple[list[str], np.ndarray]:
    """Extract deterministic integer bin ids per unitig from one CDBG colour namespace.

    When a unitig carries multiple colours in ``namespace``, selects the
    lexicographically smallest value.
    """
    from metametro import load_cdbg

    bench = Path(bench_dir)
    cdbg = load_cdbg(bench / "cdbg")
    raw_labels: list[str] = []
    sequence_ids: list[str] = []
    for unitig in cdbg.unitigs:
        values = sorted(
            cdbg.colors[cid]["value"]
            for cid in unitig.color_ids
            if cdbg.colors[cid]["namespace"] == namespace
        )
        if not values:
            raise ContractError(
                [f"Unitig {unitig.unitig_id} has no colour in namespace {namespace!r}"]
            )
        sequence_ids.append(unitig.unitig_id)
        raw_labels.append(values[0])
    palette = {label: idx for idx, label in enumerate(sorted(set(raw_labels)))}
    bin_ids = np.array([palette[label] for label in raw_labels], dtype=int)
    return sequence_ids, bin_ids


def bins_from_tsv(path: Path, sequence_ids: list[str]) -> np.ndarray:
    """Read predicted bin assignments from a 2-column TSV or CAMI binning file."""
    mapping: dict[str, str] = {}
    with Path(path).open("r", encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line or line.startswith("@") or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 2:
                continue
            if parts[0].lower() in {"sequence_id", "unitig_id", "contig_id", "sequenceid"}:
                continue
            mapping[parts[0]] = parts[1]
    missing = [seq_id for seq_id in sequence_ids if seq_id not in mapping]
    if missing:
        sample = ", ".join(missing[:5])
        raise ContractError([f"{len(missing)} sequences missing from {path}, including {sample}"])
    raw_values = [mapping[seq_id] for seq_id in sequence_ids]
    try:
        return np.array([int(val) for val in raw_values], dtype=int)
    except ValueError:
        palette = {val: idx for idx, val in enumerate(sorted(set(raw_values)))}
        return np.array([palette[val] for val in raw_values], dtype=int)


def write_binning_metrics_tsv(path: Path, row: dict[str, object]) -> None:
    """Write ``metrics.tsv`` with ``contig_f1`` alongside ``amber_f1/ap/ar``."""
    columns = [
        "label",
        "bench",
        "source",
        "n_sequences",
        "contig_f1",
        "amber_f1",
        "amber_ap",
        "amber_ar",
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    header = "\t".join(columns)
    values = []
    for col in columns:
        val = row[col]
        if isinstance(val, float):
            values.append(f"{val:.6g}")
        else:
            values.append(str(val))
    path.write_text(header + "\n" + "\t".join(values) + "\n", encoding="utf-8")


def score_bench_binning(
    bench_dir: Path,
    *,
    output: Path,
    bin_ids: np.ndarray | None = None,
    bins_tsv: Path | None = None,
    namespace: str = "composition",
    label: str = "metametro",
    amber_scorer=None,
) -> dict[str, float]:
    """Score binning predictions on a bench with ``ground_truth/`` using contig F1 and AMBER.

    Writes ``<output>/amber_work/gold_standard_genome.tsv``, ``<output>/amber_work/bins.tsv``,
    and ``<output>/metrics.tsv`` containing ``contig_f1`` alongside ``amber_f1``,
    ``amber_ap``, and ``amber_ar``.
    """
    from metametro.bench.scoring.assembly_binning.universal.contig_f1 import contig_f1

    bench = Path(bench_dir)
    out = Path(output)
    out.mkdir(parents=True, exist_ok=True)
    sequence_ids, gold = gold_from_bench(bench)

    if bin_ids is not None:
        pred = np.asarray(bin_ids, dtype=int)
        source = "array"
    elif bins_tsv is not None:
        pred = bins_from_tsv(Path(bins_tsv), sequence_ids)
        source = str(bins_tsv)
    else:
        ns_ids, pred = bins_from_cdbg_namespace(bench, namespace=namespace)
        if ns_ids != sequence_ids:
            raise ContractError(["CDBG unitig order mismatch between gold and bins"])
        source = f"cdbg:{namespace}"

    genomes = sorted({genome_id for genome_id, _length in gold.values()})
    genome_index = {gid: idx for idx, gid in enumerate(genomes)}
    true_labels = np.array([genome_index[gold[seq_id][0]] for seq_id in sequence_ids], dtype=int)
    cf1 = contig_f1(true_labels, pred)

    work = out / "amber_work"
    work.mkdir(parents=True, exist_ok=True)
    write_gold_tsv(work / "gold_standard_genome.tsv", gold, sequence_ids)
    write_binning_tsv(work / "bins.tsv", sequence_ids, pred)

    scorer = score_bins if amber_scorer is None else amber_scorer
    amber_scores = scorer(sequence_ids, pred, gold, work, label=label)
    scores = {
        "contig_f1": float(cf1),
        "amber_f1": float(amber_scores["amber_f1"]),
        "amber_ap": float(amber_scores["amber_ap"]),
        "amber_ar": float(amber_scores["amber_ar"]),
    }
    write_binning_metrics_tsv(
        out / "metrics.tsv",
        {
            "label": label,
            "bench": _bench_label(bench),
            "source": source,
            "n_sequences": len(sequence_ids),
            **scores,
        },
    )
    return scores


def _bench_label(bench: Path) -> str:
    manifest = bench / "manifest.yaml"
    if manifest.is_file():
        for line in manifest.read_text(encoding="utf-8").splitlines():
            if line.startswith("bench:"):
                name = line.split(":", 1)[1].strip()
                if name:
                    return name
    return bench.name
