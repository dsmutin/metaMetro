"""Benchmark names, assemblers, and the properties that enter the output path."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass

from metametro.errors import ContractError

VALID_LIBRARY_LAYOUTS = frozenset({"", "SE", "PE"})


@dataclass(frozen=True)
class LibrarySpec:
    """Explicit sequencing library declaration for a read-based benchmark (#1361).

    ``library_id`` distinguishes libraries within the same biological sample
    (``sample_id``), e.g. Illumina and ONT reads of one community (#297).
    ``technology`` names the platform (such as ``illumina``, ``ont``,
    ``pacbio``, or ``synthetic``). ``layout`` is ``"SE"``, ``"PE"``, or ``""``.
    """

    library_id: str
    technology: str
    layout: str = ""
    sample_id: str = ""

    def __post_init__(self) -> None:
        if not self.library_id or not self.library_id.strip():
            raise ContractError(["LibrarySpec.library_id must be non-empty"])
        if not self.technology or not self.technology.strip():
            raise ContractError(["LibrarySpec.technology must be non-empty"])
        if self.layout not in VALID_LIBRARY_LAYOUTS:
            raise ContractError([f"LibrarySpec.layout must be 'SE', 'PE', or empty, got {self.layout!r}"])

    def to_manifest_dict(self) -> dict[str, str]:
        """Serialize to the ``manifest.yaml`` ``libraries`` entry shape."""
        entry: dict[str, str] = {
            "library_id": self.library_id,
            "technology": self.technology,
        }
        if self.layout:
            entry["layout"] = self.layout
        if self.sample_id:
            entry["sample_id"] = self.sample_id
        return entry

    @classmethod
    def from_manifest_dict(cls, data: object) -> "LibrarySpec":
        """Parse one ``manifest.yaml`` ``libraries`` entry."""
        if not isinstance(data, Mapping):
            raise ContractError([f"manifest libraries entry must be a mapping, got {type(data).__name__}"])
        return cls(
            library_id=str(data.get("library_id", "")).strip(),
            technology=str(data.get("technology", "")).strip(),
            layout=str(data.get("layout", "")).strip(),
            sample_id=str(data.get("sample_id", "")).strip(),
        )


@dataclass(frozen=True)
class BenchSpec:
    """One benchmark the ``benchbuild`` command can materialise.

    ``properties`` is the last path segment under
    ``data/bench/{name}/{assembler}/{properties}``. It records the knobs that
    change the graph (read budget, k, seed) and is not a machine path.
    ``gold_namespaces`` are the evaluation targets of this bench: colours,
    columns, or labels in these namespaces are moved to ``ground_truth/`` and
    are never readable as colours. ``canonical_identity`` is the
    ``identity.sha256`` of a default build (``colourings=None``, no classifier
    paths) when it is reproducible from pinned inputs, else ``""``;
    ``canonical_gold`` is that build's ``gold_sha256``. ``libraries`` lists
    the explicit sequencing libraries (``library_id``, ``technology``, optional
    ``layout`` and ``sample_id``) for read-based benches.
    """

    name: str
    assembler: str
    properties: str
    summary: str
    scoring: tuple[str, ...]
    kind: str
    legacy_names: tuple[str, ...] = ()
    score_rank: str = ""
    total_reads: int = 0
    pair_count: int = 0
    domain_count: int = 0
    k: int = 0
    parent: str = ""
    gold_namespaces: tuple[str, ...] = ("taxon",)
    canonical_identity: str = ""
    canonical_gold: str = ""
    libraries: tuple[LibrarySpec, ...] = ()

    def __post_init__(self) -> None:
        seen: set[str] = set()
        for lib in self.libraries:
            if lib.library_id in seen:
                raise ContractError([f"duplicate library_id in BenchSpec {self.name!r}: {lib.library_id!r}"])
            seen.add(lib.library_id)

    def path_parts(self) -> tuple[str, str, str]:
        """Return ``(name, assembler, properties)`` for the default output tree."""
        return (self.name, self.assembler, self.properties)
