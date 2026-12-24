"""Taxonomic read-binning evaluation under the Kraken 2 contract (#1362, S5.4).

Each evaluable fragment (paired mates ``/1`` and ``/2`` count as one fragment)
is classified at a chosen taxonomic rank into one of four mutually exclusive
outcomes:

- ``correct`` (TP): predicted taxid equals the truth ancestor at ``rank`` or is
  a descendant of it.
- ``vague_ancestor`` (VP): predicted taxid is a strict ancestor of the truth
  ancestor at ``rank`` (coarser than ``rank``, including root ``1``).
- ``incorrect`` (FP): predicted taxid is non-zero and neither at/below nor an
  ancestor of the truth ancestor at ``rank``.
- ``unclassified`` (FN): no call, status ``U``, or taxid ``0``.

Metrics follow Wood et al. (2019) / Kraken 2:

- ``sensitivity = TP / total`` (over all evaluable fragments, including FN and VP)
- ``ppv = TP / (TP + FP)`` (vague ancestors are excluded from the PPV denominator)
- ``f1 = 2 * sensitivity * ppv / (sensitivity + ppv)``
- ``coverage = (TP + FP + VP) / total``
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path

from metametro.errors import ContractError
from metametro.tables import read_tsv

SUPPORTED_RANKS: tuple[str, ...] = (
    "species",
    "genus",
    "family",
    "order",
    "class",
    "phylum",
    "kingdom",
    "superkingdom",
    "domain",
)
_SUPPORTED_RANK_SET = frozenset(SUPPORTED_RANKS)


@dataclass(frozen=True)
class ReadBinningScore:
    """Per-rank taxonomic read-binning score under the Kraken 2 contract."""

    rank: str
    truth_source: str
    total: int
    correct: int
    incorrect: int
    unclassified: int
    vague_ancestor: int
    ambiguous_skipped: int
    sensitivity: float
    ppv: float
    f1: float
    coverage: float

    @property
    def tp(self) -> int:
        return self.correct

    @property
    def fp(self) -> int:
        return self.incorrect

    @property
    def fn(self) -> int:
        return self.unclassified

    @property
    def vp(self) -> int:
        return self.vague_ancestor

    def to_dict(self) -> dict[str, object]:
        return {
            "rank": self.rank,
            "truth_source": self.truth_source,
            "total": self.total,
            "correct": self.correct,
            "incorrect": self.incorrect,
            "unclassified": self.unclassified,
            "vague_ancestor": self.vague_ancestor,
            "tp": self.tp,
            "fp": self.fp,
            "fn": self.fn,
            "vp": self.vp,
            "ambiguous_skipped": self.ambiguous_skipped,
            "sensitivity": self.sensitivity,
            "ppv": self.ppv,
            "f1": self.f1,
            "coverage": self.coverage,
        }


def _canonical_fragment_id(read_id: str, *, strip_mate_suffix: bool = True) -> str:
    token = read_id.strip()
    if strip_mate_suffix and (token.endswith("/1") or token.endswith("/2")):
        return token[:-2]
    return token


def load_taxdump_nodes(nodes_dmp: str | Path) -> tuple[dict[int, int], dict[int, str]]:
    """Load ``(parents, ranks)`` mappings from an NCBI ``nodes.dmp`` file."""
    path = Path(nodes_dmp)
    if not path.is_file():
        raise ContractError([f"missing NCBI nodes.dmp: {path}"])
    parents: dict[int, int] = {}
    ranks: dict[int, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        parts = [field.strip() for field in line.split("|")]
        if len(parts) < 3:
            raise ContractError([f"malformed nodes.dmp line in {path}: {line!r}"])
        try:
            taxid = int(parts[0])
            parent_id = int(parts[1])
        except ValueError as exc:
            raise ContractError([f"non-integer taxid in {path}: {line!r}"]) from exc
        parents[taxid] = parent_id
        ranks[taxid] = parts[2]
    if not parents:
        raise ContractError([f"empty nodes.dmp: {path}"])
    return parents, ranks


def _lineage(taxid: int, parents: Mapping[int, int]) -> list[int]:
    """Return ``[taxid, parent, ..., root]`` without looping on cycles."""
    if taxid <= 0 or taxid not in parents:
        return []
    chain: list[int] = []
    seen: set[int] = set()
    current = taxid
    while current not in seen:
        seen.add(current)
        chain.append(current)
        parent = parents.get(current)
        if parent is None or parent == current:
            break
        current = parent
    return chain


def _ancestor_at_rank(
    taxid: int,
    parents: Mapping[int, int],
    ranks: Mapping[int, str],
    target_rank: str,
) -> int | None:
    for node in _lineage(taxid, parents):
        if ranks.get(node, "") == target_rank:
            return node
    return None


def classify_read_call(
    pred_taxid: int | None,
    true_taxid: int,
    parents: Mapping[int, int],
    ranks: Mapping[int, str],
    *,
    rank: str = "species",
) -> str:
    """Classify one fragment call against truth at ``rank``.

    Returns one of ``"correct"``, ``"incorrect"``, ``"unclassified"``,
    ``"vague_ancestor"``.
    """
    if rank not in _SUPPORTED_RANK_SET:
        raise ContractError([f"unsupported evaluation rank {rank!r}; expected one of {', '.join(SUPPORTED_RANKS)}"])
    true_at_rank = _ancestor_at_rank(true_taxid, parents, ranks, rank)
    if true_at_rank is None:
        raise ContractError([f"true taxid {true_taxid} has no ancestor at rank {rank!r}"])
    if pred_taxid is None or pred_taxid <= 0:
        return "unclassified"
    pred_lineage = _lineage(pred_taxid, parents)
    if true_at_rank in pred_lineage:
        return "correct"
    true_strict_ancestors = set(_lineage(true_at_rank, parents)) - {true_at_rank}
    if pred_taxid in true_strict_ancestors:
        return "vague_ancestor"
    return "incorrect"


def parse_kraken2_read_calls(
    path: str | Path,
    *,
    strip_mate_suffix: bool = True,
) -> dict[str, int]:
    """Parse standard Kraken 2 per-read output into ``{fragment_id: taxid}``.

    Status ``U`` maps to ``0``. Paired mates ending in ``/1`` and ``/2`` are
    collapsed to one fragment id when ``strip_mate_suffix`` is true; conflicting
    taxids for mates of the same fragment raise ``ContractError``.
    """
    file_path = Path(path)
    if not file_path.is_file():
        raise ContractError([f"missing Kraken 2 output: {file_path}"])
    calls: dict[str, int] = {}
    for line_no, raw in enumerate(file_path.read_text(encoding="utf-8").splitlines(), start=1):
        if not raw.strip():
            continue
        fields = raw.split("\t")
        if len(fields) < 3:
            raise ContractError([f"malformed Kraken 2 line {line_no} in {file_path}: expected >= 3 tab columns"])
        status = fields[0].strip()
        if status not in {"C", "U"}:
            raise ContractError([f"unexpected Kraken 2 status {status!r} at line {line_no} in {file_path}"])
        seq_id = fields[1].strip()
        if not seq_id:
            raise ContractError([f"empty sequence id at line {line_no} in {file_path}"])
        try:
            taxid = 0 if status == "U" else int(fields[2].strip())
        except ValueError as exc:
            raise ContractError([f"non-integer taxid {fields[2]!r} at line {line_no} in {file_path}"]) from exc
        frag_id = _canonical_fragment_id(seq_id, strip_mate_suffix=strip_mate_suffix)
        prev = calls.get(frag_id)
        if prev is not None and prev != taxid:
            raise ContractError(
                [f"conflicting mate calls for fragment {frag_id!r} in {file_path}: {prev} vs {taxid}"]
            )
        calls[frag_id] = taxid
    return calls


def _collapse_mapping(
    mapping: Mapping[str, int],
    *,
    strip_mate_suffix: bool,
    label: str,
) -> dict[str, int]:
    collapsed: dict[str, int] = {}
    for read_id, taxid in mapping.items():
        frag_id = _canonical_fragment_id(read_id, strip_mate_suffix=strip_mate_suffix)
        prev = collapsed.get(frag_id)
        if prev is not None and prev != taxid:
            raise ContractError([f"conflicting {label} taxids for fragment {frag_id!r}: {prev} vs {taxid}"])
        collapsed[frag_id] = taxid
    return collapsed


def score_read_binning(
    predictions: Mapping[str, int],
    truth_taxids: Mapping[str, int],
    parents: Mapping[int, int],
    ranks: Mapping[int, str],
    *,
    rank: str = "species",
    truth_source: str = "read_to_genome",
    strip_mate_suffix: bool = True,
    ambiguous_skipped: int = 0,
) -> ReadBinningScore:
    """Score per-fragment taxonomic predictions against ground truth at ``rank``."""
    if rank not in _SUPPORTED_RANK_SET:
        raise ContractError([f"unsupported evaluation rank {rank!r}; expected one of {', '.join(SUPPORTED_RANKS)}"])
    norm_truth = _collapse_mapping(truth_taxids, strip_mate_suffix=strip_mate_suffix, label="truth")
    norm_pred = _collapse_mapping(predictions, strip_mate_suffix=strip_mate_suffix, label="prediction")

    counts = {
        "correct": 0,
        "incorrect": 0,
        "unclassified": 0,
        "vague_ancestor": 0,
    }
    for frag_id, true_taxid in norm_truth.items():
        outcome = classify_read_call(
            norm_pred.get(frag_id, 0),
            true_taxid,
            parents,
            ranks,
            rank=rank,
        )
        counts[outcome] += 1

    tp = counts["correct"]
    fp = counts["incorrect"]
    fn = counts["unclassified"]
    vp = counts["vague_ancestor"]
    total = tp + fp + fn + vp
    sensitivity = tp / total if total > 0 else 0.0
    ppv = tp / (tp + fp) if (tp + fp) > 0 else 0.0
    f1 = (2.0 * sensitivity * ppv / (sensitivity + ppv)) if (sensitivity + ppv) > 0.0 else 0.0
    coverage = (tp + fp + vp) / total if total > 0 else 0.0

    return ReadBinningScore(
        rank=rank,
        truth_source=truth_source,
        total=total,
        correct=tp,
        incorrect=fp,
        unclassified=fn,
        vague_ancestor=vp,
        ambiguous_skipped=ambiguous_skipped,
        sensitivity=sensitivity,
        ppv=ppv,
        f1=f1,
        coverage=coverage,
    )


def score_kraken2_output(
    kraken_output: str | Path,
    read_to_genome: str | Path,
    genome_to_taxid: Mapping[str, int],
    nodes_dmp: str | Path,
    *,
    rank: str = "species",
    truth_source: str = "read_to_genome.tsv",
    strip_mate_suffix: bool = True,
) -> ReadBinningScore:
    """Evaluate a Kraken 2 per-read output file against ``read_to_genome.tsv``."""
    truth_path = Path(read_to_genome)
    if not truth_path.is_file():
        raise ContractError([f"missing read_to_genome table: {truth_path}"])
    headers, rows = read_tsv(truth_path)
    for col in ("read_id", "genome_id"):
        if col not in headers:
            raise ContractError([f"{truth_path} is missing required column {col!r}"])

    truth_taxids: dict[str, int] = {}
    ambiguous_frags: set[str] = set()
    for row in rows:
        read_id = row.get("read_id", "").strip()
        if not read_id:
            continue
        frag_id = _canonical_fragment_id(read_id, strip_mate_suffix=strip_mate_suffix)
        if row.get("ambiguous", "no").strip().lower() == "yes":
            ambiguous_frags.add(frag_id)
            continue
        genome_id = row.get("genome_id", "").strip()
        if genome_id not in genome_to_taxid:
            raise ContractError([f"unknown genome_id {genome_id!r} in {truth_path}"])
        taxid = int(genome_to_taxid[genome_id])
        prev = truth_taxids.get(frag_id)
        if prev is not None and prev != taxid:
            raise ContractError([f"conflicting truth taxids for fragment {frag_id!r} in {truth_path}: {prev} vs {taxid}"])
        truth_taxids[frag_id] = taxid

    # If one mate was marked ambiguous, exclude the fragment from unambiguous truth.
    for frag_id in ambiguous_frags:
        truth_taxids.pop(frag_id, None)

    parents, ranks = load_taxdump_nodes(nodes_dmp)
    predictions = parse_kraken2_read_calls(kraken_output, strip_mate_suffix=strip_mate_suffix)
    return score_read_binning(
        predictions,
        truth_taxids,
        parents,
        ranks,
        rank=rank,
        truth_source=truth_source,
        strip_mate_suffix=strip_mate_suffix,
        ambiguous_skipped=len(ambiguous_frags),
    )
