"""Stable identity of a built graph or of a pinned contract.

The digest covers topology, sequence, colour sets, and gold labels moved to
``ground_truth/``. It does not cover
unitig ids, dense ids, or filesystem paths.
"""

from __future__ import annotations

import hashlib
from pathlib import Path

from typing import Sequence

from metametro.formats.cfa.model import CfaGraph


def _colour(row: dict[str, str]) -> str:
    return row.get("color_set", row.get("colors", ""))


def graph_identity(
    graph: CfaGraph,
    *,
    colourings: tuple[str, ...],
    ground_truth: Sequence[str] = (),
    extra: Sequence[str] = (),
) -> str:
    """SHA-256 of the coloured CFA, independent of directory layout.

    ``ground_truth`` lines (gold labels moved off the graph) are appended when
    given, so two builds with different gold labels differ in identity.
    """
    lines = [
        f"graph_id\t{graph.metadata.get('graph_id', '')}",
        f"graph_type\t{graph.metadata.get('graph_type', '')}",
        f"k\t{graph.metadata.get('k', '')}",
        "colourings\t" + ",".join(colourings),
    ]
    for row in graph.nodes:
        node_id = row["node_id"]
        lines.append(f"node\t{node_id}\t{graph.sequences[node_id]}\t{_colour(row)}")
    for row in graph.edges:
        lines.append(
            f"edge\t{row['edge_id']}\t{row['source']}\t{row['target']}\t"
            f"{row.get('orientation', '++')}\t{_colour(row)}"
        )
    for row in graph.colors or []:
        lines.append(f"palette\t{row.get('color_id', '')}\t{row.get('namespace', '')}\t{row.get('value', '')}")
    lines.extend(ground_truth)
    lines.extend(extra)
    payload = "\n".join(lines) + "\n"
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


def contract_identity(path: Path) -> str:
    """SHA-256 of ``contract/`` and ``ground_truth/`` only.

    ``manifest.yaml`` and ``identity.sha256`` are not part of the digest, so
    recording the digest does not change it.
    """
    files: list[Path] = []
    for folder in ("contract", "ground_truth"):
        root = path / folder
        if root.is_dir():
            files.extend(item for item in root.rglob("*") if item.is_file())
    files.sort()
    digest = hashlib.sha256()
    for item in files:
        digest.update(str(item.relative_to(path)).encode("utf-8"))
        digest.update(b"\0")
        digest.update(item.read_bytes())
        digest.update(b"\0")
    return digest.hexdigest()


def write_identity(path: Path, digest: str) -> None:
    """Write ``identity.sha256`` as ``<digest>  identity``."""
    path.write_text(f"{digest}  identity\n", encoding="utf-8")


def _resolve_git_dir(root: Path) -> Path | None:
    dot_git = root / ".git"
    if dot_git.is_dir():
        return dot_git
    if dot_git.is_file():
        line = dot_git.read_text(encoding="utf-8").strip()
        if line.startswith("gitdir:"):
            target = Path(line.split(":", 1)[1].strip())
            return target if target.is_absolute() else (root / target).resolve()
    return None


def _is_sha40(value: str) -> bool:
    return len(value) == 40 and all(ch in "0123456789abcdefABCDEF" for ch in value)


def metametro_commit() -> str | None:
    """Return the 40-char git HEAD SHA of the MetaMetro checkout, or ``None`` outside git."""
    git_dir = _resolve_git_dir(Path(__file__).resolve().parents[3])
    if git_dir is None:
        return None
    head_path = git_dir / "HEAD"
    if not head_path.is_file():
        return None
    head = head_path.read_text(encoding="utf-8").strip()
    if _is_sha40(head):
        return head.lower()
    if not head.startswith("ref:"):
        return None
    ref = head.split(":", 1)[1].strip()
    search_dirs = [git_dir]
    commondir = git_dir / "commondir"
    if commondir.is_file():
        common = Path(commondir.read_text(encoding="utf-8").strip())
        search_dirs.append(common if common.is_absolute() else (git_dir / common).resolve())
    for base in search_dirs:
        ref_file = base / ref
        if ref_file.is_file():
            sha = ref_file.read_text(encoding="utf-8").strip()
            if _is_sha40(sha):
                return sha.lower()
        packed = base / "packed-refs"
        if packed.is_file():
            for raw in packed.read_text(encoding="utf-8").splitlines():
                line = raw.strip()
                if not line or line.startswith(("#", "^")):
                    continue
                parts = line.split()
                if len(parts) >= 2 and parts[1] == ref and _is_sha40(parts[0]):
                    return parts[0].lower()
    return None
