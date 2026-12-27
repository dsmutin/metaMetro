"""Build one benchmark into a contract and, when tools allow, three graphs."""

from __future__ import annotations

import math
import shutil
import subprocess
import sys
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

from metametro.bench.colourings import BuildContext
from metametro.bench.data.universal.catalog import (
    classifier_pin,
    require_programs,
    write_community_contract,
    write_external_contract,
)
from metametro.bench.data.universal.community import highest_megahit_contigs, load_pairs
import metametro
from metametro.bench.identity import contract_identity, metametro_commit, write_identity
from metametro.bench.materialize import Materialized, materialize
from metametro.bench.paths import default_outdir, repo_root
from metametro.bench.registry import PREPARE, resolve
from metametro.bench.spec import BenchSpec
from metametro.contracts.assembly import fastg_to_cfa
from metametro.errors import ContractError
from metametro.tables import read_yaml, write_yaml


@dataclass(frozen=True)
class BuildResult:
    """One finished ``benchbuild`` run."""

    spec: BenchSpec
    outdir: Path
    identity: str
    colourings: tuple[str, ...]
    status: str


@dataclass(frozen=True)
class ClassifierInputs:
    """Kraken2/Kaiju/Metax paths and composition parameters given to ``build``. ``None`` means not given."""

    kraken_db: Path | None = None
    kraken_output: Path | None = None
    kaiju_db: Path | None = None
    kaiju_output: Path | None = None
    metax_db: Path | None = None
    metax_dmp_dir: Path | None = None
    metax_output: Path | None = None
    composition_k: int | None = None
    composition_n_clusters: int | None = None
    edge_colouring_mode: str | None = None
    edge_colouring_threshold: float | None = None
    evidence_fasta: Path | None = None
    evidence_paf: Path | None = None

    def given(self) -> dict[str, Path]:
        """Return the classifier paths that were given, by ``BuildContext`` field name."""
        paths = (
            ("kraken_db", self.kraken_db),
            ("kraken_output", self.kraken_output),
            ("kaiju_db", self.kaiju_db),
            ("kaiju_output", self.kaiju_output),
            ("metax_db", self.metax_db),
            ("metax_dmp_dir", self.metax_dmp_dir),
            ("metax_output", self.metax_output),
            ("evidence_fasta", self.evidence_fasta),
            ("evidence_paf", self.evidence_paf),
        )
        return {name: Path(value) for name, value in paths if value is not None}

    def composition_params(self) -> dict[str, int]:
        """Return composition k-mer / cluster parameters that were given."""
        params: dict[str, int] = {}
        if self.composition_k is not None:
            params["composition_k"] = self.composition_k
        if self.composition_n_clusters is not None:
            params["composition_n_clusters"] = self.composition_n_clusters
        if self.edge_colouring_mode is not None:
            params["edge_colouring_mode"] = self.edge_colouring_mode
        if self.edge_colouring_threshold is not None:
            params["edge_colouring_threshold"] = self.edge_colouring_threshold
        return params

    def check(self) -> None:
        """Raise ``ContractError`` for missing paths or invalid composition parameters."""
        errors = [
            f"{name} (--{name.replace('_', '-')}) does not exist: {path}"
            for name, path in self.given().items()
            if not path.exists()
        ]
        if self.composition_k is not None:
            if isinstance(self.composition_k, bool) or not isinstance(self.composition_k, int):
                errors.append(f"composition_k (--composition-k) must be an integer, got {self.composition_k!r}")
            elif not (1 <= self.composition_k <= 6):
                errors.append(f"composition_k (--composition-k) must be between 1 and 6, got {self.composition_k}")
        if self.composition_n_clusters is not None:
            if isinstance(self.composition_n_clusters, bool) or not isinstance(self.composition_n_clusters, int):
                errors.append(
                    f"composition_n_clusters (--composition-n-clusters) must be an integer, got {self.composition_n_clusters!r}"
                )
            elif self.composition_n_clusters < 2:
                errors.append(
                    f"composition_n_clusters (--composition-n-clusters) must be >= 2, got {self.composition_n_clusters}"
                )
        if self.edge_colouring_mode is not None and self.edge_colouring_mode not in {"average", "intersection"}:
            errors.append(
                f"edge_colouring_mode (--edge-colouring-mode) must be 'average' or 'intersection', got {self.edge_colouring_mode!r}"
            )
        if self.edge_colouring_threshold is not None:
            t = self.edge_colouring_threshold
            if isinstance(t, bool) or not isinstance(t, (int, float)) or not math.isfinite(t) or not (0.0 < float(t) <= 1.0):
                errors.append(
                    f"edge_colouring_threshold (--edge-colouring-threshold) must be in (0, 1], got {t!r}"
                )
        if errors:
            raise ContractError(errors)

    def context(self, colourings: tuple[str, ...] | None, **found: object) -> BuildContext:
        """Return a ``BuildContext``. Given paths and composition parameters win over ``found``."""
        return BuildContext(selected=colourings, **{**found, **self.given(), **self.composition_params()})


def _collect_errors(check: Callable[[], object], errors: list[str]) -> None:
    try:
        check()
    except ContractError as exc:
        errors.extend(exc.errors)


def check_ready(
    name: str,
    *,
    gtfs: Path | None = None,
    root: Path | None = None,
    kraken_db: Path | None = None,
    kraken_output: Path | None = None,
) -> list[str]:
    """Return missing prerequisites for building ``name`` with ``execute=True``.

    Checks pinned genomes (including the ``metametro benchfetch`` command),
    required external programs, pins, parent/classifier-DB FASTA and reports
    for child community benches, and ``--gtfs`` for ``spb_ground_transit`` in
    one pass. Resolves ``repo_root()`` only for benchmarks that need repo files
    so installed packages can build ``inprocess``, ``roxel``, and
    ``spb_ground_transit`` with ``--outdir`` outside a checkout.
    """
    spec = resolve(name)
    missing: list[str] = []
    if spec.kind == "inprocess":
        return missing
    if spec.kind == "community":
        programs = (
            ("samovar", "megahit", "megahit_toolkit")
            if spec.parent
            else ("datasets", "samovar", "megahit", "megahit_toolkit")
        )
        _collect_errors(lambda: require_programs(spec, programs), missing)
        if spec.parent:
            base = Path(root) if root is not None else repo_root()
            _collect_errors(lambda: _require_parent_fasta(spec, base), missing)
        return missing
    if spec.kind == "external":
        if spec.name == "phage_species_5_hybrid":
            from metametro.bench import genomes as genomes_module

            base = Path(root) if root is not None else repo_root()
            _collect_errors(
                lambda: genomes_module.check_genomes(spec.name, base / "data" / "raw" / "genomes"),
                missing,
            )
            _collect_errors(
                lambda: require_programs(spec, ("samovar", "flye", "megahit", "megahit_toolkit", "minimap2")),
                missing,
            )
            return missing
        if spec.name.startswith("phage_species_5"):
            from metametro.bench import genomes as genomes_module
            from metametro.bench.kraken_pin import kraken_pin

            base = Path(root) if root is not None else repo_root()
            _collect_errors(
                lambda: genomes_module.check_genomes(spec.name, base / "data" / "raw" / "genomes"),
                missing,
            )
            _collect_errors(
                lambda: require_programs(spec, ("samovar", "megahit", "megahit_toolkit")),
                missing,
            )
            if kraken_db is None and kraken_output is None:
                _collect_errors(lambda: kraken_pin(spec.name), missing)
            return missing
        if spec.name == "roxel":
            _collect_errors(lambda: require_programs(spec, ("Rscript",)), missing)
            return missing
        if spec.name == "spb_ground_transit":
            if gtfs is None or not Path(gtfs).is_file():
                missing.append("spb_ground_transit needs an existing GTFS zip passed as --gtfs")
            return missing
        missing.append(f"no executor for {spec.name}")
        return missing
    missing.append(f"unknown benchmark kind {spec.kind}")
    return missing


def build(
    name: str,
    *,
    outdir: Path | None = None,
    colourings: tuple[str, ...] | None = None,
    root: Path | None = None,
    execute: bool = False,
    gtfs: Path | None = None,
    kraken_db: Path | None = None,
    kraken_output: Path | None = None,
    kaiju_db: Path | None = None,
    kaiju_output: Path | None = None,
    metax_db: Path | None = None,
    metax_dmp_dir: Path | None = None,
    metax_output: Path | None = None,
    composition_k: int | None = None,
    composition_n_clusters: int | None = None,
    edge_colouring_mode: str | None = None,
    edge_colouring_threshold: float | None = None,
    evidence_fasta: Path | None = None,
    evidence_paf: Path | None = None,
    input_variant: str | None = None,
) -> BuildResult:
    """Build ``name``.

    In-process benchmarks always write CFA, CDBG, and CGT. Community and
    external benchmarks always write their contract. They download and assemble
    only when ``execute`` is true, and they stop if a required program is
    missing. ``colourings`` restricts the registry. ``None`` applies every
    colouring that can run, including colourings registered later.
    ``kraken_db``, ``kraken_output``, ``kaiju_db``, and ``kaiju_output`` go
    to the colourings of every benchmark kind. A given path wins over one found
    under ``work/``. A given path that does not exist raises ``ContractError``
    before anything is written.
    """
    spec = resolve(name)
    classifiers = ClassifierInputs(
        kraken_db,
        kraken_output,
        kaiju_db,
        kaiju_output,
        metax_db,
        metax_dmp_dir,
        metax_output,
        composition_k,
        composition_n_clusters,
        edge_colouring_mode,
        edge_colouring_threshold,
        evidence_fasta,
        evidence_paf,
    )
    classifiers.check()
    destination = Path(outdir) if outdir is not None else default_outdir(spec, root=root)
    if destination.exists() and any(destination.iterdir()):
        raise ContractError([f"output directory is not empty: {destination}"])
    if input_variant is not None:
        from metametro.bench.sample_variants import check_input_variant

        check_input_variant(spec.name, input_variant)
    if spec.kind == "inprocess":
        return _inprocess(spec, destination, colourings, classifiers, requested=name, input_variant=input_variant)
    if spec.kind == "community":
        return _community(
            spec, destination, colourings, classifiers, execute=execute, requested=name
        )
    if spec.kind == "external":
        return _external(
            spec, destination, colourings, classifiers, execute=execute, gtfs=gtfs, requested=name
        )
    raise ContractError([f"unknown benchmark kind {spec.kind}"])


def build_all(
    *,
    execute: bool = False,
    gtfs: Path | None = None,
    root: Path | None = None,
    kraken_db: Path | None = None,
    kraken_output: Path | None = None,
    kaiju_db: Path | None = None,
    kaiju_output: Path | None = None,
    metax_db: Path | None = None,
    metax_dmp_dir: Path | None = None,
    metax_output: Path | None = None,
    composition_k: int | None = None,
    composition_n_clusters: int | None = None,
    edge_colouring_mode: str | None = None,
    edge_colouring_threshold: float | None = None,
    evidence_fasta: Path | None = None,
    evidence_paf: Path | None = None,
) -> list[BuildResult]:
    """Build every registered benchmark.

    In-process graphs are always materialised. Community and external benches
    write their contract. They download and assemble only when ``execute`` is
    true. A directory that already has ``manifest.yaml`` and ``identity.sha256``
    is left as it is. Classifier paths go to every benchmark that is built.
    """
    from metametro.bench.registry import list_specs

    results: list[BuildResult] = []
    for spec in list_specs():
        destination = default_outdir(spec, root=root)
        if (destination / "manifest.yaml").is_file() and (destination / "identity.sha256").is_file():
            from metametro.bench.ground_truth import check_gold_digest

            check_gold_digest(destination)
            existing_manifest = read_yaml(destination / "manifest.yaml") or {}
            if existing_manifest.get("status") == "built":
                existing_features = existing_manifest.get("features") or {}
                existing_k = existing_features.get("kmer_k", 4)
                wanted_k = composition_k if composition_k is not None else 4
                if existing_k != wanted_k:
                    raise ContractError(
                        [
                            f"{spec.name} at {destination} was built with kmer_k={existing_k}, "
                            f"not composition_k={wanted_k}; rebuild into a clean directory"
                        ]
                    )
                existing_n = existing_manifest.get("composition_n_clusters", 8)
                wanted_n = composition_n_clusters if composition_n_clusters is not None else 8
                if existing_n != wanted_n:
                    raise ContractError(
                        [
                            f"{spec.name} at {destination} was built with "
                            f"composition_n_clusters={existing_n}, "
                            f"not {wanted_n}; rebuild into a clean directory"
                        ]
                    )
            results.append(
                BuildResult(
                    spec=spec,
                    outdir=destination,
                    identity=(destination / "identity.sha256").read_text(encoding="utf-8").split()[0],
                    colourings=(),
                    status="present",
                )
            )
            continue
        results.append(
            build(
                spec.name,
                execute=execute if spec.kind != "inprocess" else False,
                gtfs=gtfs,
                root=root,
                kraken_db=kraken_db,
                kraken_output=kraken_output,
                kaiju_db=kaiju_db,
                kaiju_output=kaiju_output,
                metax_db=metax_db,
                metax_dmp_dir=metax_dmp_dir,
                metax_output=metax_output,
                composition_k=composition_k,
                composition_n_clusters=composition_n_clusters,
                edge_colouring_mode=edge_colouring_mode,
                edge_colouring_threshold=edge_colouring_threshold,
                evidence_fasta=evidence_fasta,
                evidence_paf=evidence_paf,
            )
        )
    return results


def _finish_manifest(
    spec: BenchSpec,
    destination: Path,
    *,
    status: str,
    identity: str,
    colourings: tuple[str, ...],
    colourings_requested: tuple[str, ...] | None = None,
    requested: str,
    tools: dict[str, str] | None = None,
) -> None:
    manifest = {
        "bench": spec.name,
        "assembler": spec.assembler,
        "properties": spec.properties,
        "status": status,
        "colourings": list(colourings),
        "colourings_requested": None if colourings_requested is None else list(colourings_requested),
        "metametro_version": metametro.__version__,
        "metametro_commit": metametro_commit(),
        "identity": identity,
        "scoring": list(spec.scoring),
        "gold_namespaces": list(spec.gold_namespaces),
    }
    if spec.libraries:
        manifest["libraries"] = [lib.to_manifest_dict() for lib in spec.libraries]
    if requested != spec.name:
        manifest["requested_name"] = requested
    if tools is not None:
        manifest["tools"] = dict(tools)
    previous = destination / "manifest.yaml"
    if status == "built" and previous.is_file():
        written = read_yaml(previous)
        for key in ("features", "gold_sha256", "composition_n_clusters", "edge_colouring", "edge_decaying"):
            if written.get(key) is not None:
                manifest[key] = written[key]
        if "libraries" not in manifest and written.get("libraries") is not None:
            manifest["libraries"] = written["libraries"]
    write_yaml(destination / "manifest.yaml", manifest)


def _conditional_samples(destination: Path, ctx: BuildContext, gold_namespaces: tuple[str, ...]) -> str:
    """Paint conditional-sample ``sample`` colours on the written graphs (#1175).

    Runs after ``materialize``, whose colourings may replace earlier colours, and
    returns the identity of the painted CFA, computed the same way as
    ``materialize`` does (coloured CFA, applied colourings, gold labels).
    """
    from metametro.bench.features import node_feature_layer
    from metametro.bench.ground_truth import gold_identity_lines
    from metametro.bench.identity import graph_identity
    from metametro.bench.leakage import assert_cgt_no_target_leak
    from metametro.bench.sample_variants import paint_conditional_samples
    from metametro.converters.cdbg_to_cgt import cdbg_to_cgt
    from metametro.converters.cfa_to_cdbg import cfa_to_cdbg
    from metametro.formats.cdbg.io import dump_cdbg
    from metametro.formats.cfa.io import dump_cfa, load_cfa
    from metametro.formats.cgt.io import dump_cgt
    from metametro.identity import assert_cgt_matches_cdbg

    coloured = paint_conditional_samples(load_cfa(destination / "cfa"), destination)
    dump_cfa(coloured, destination / "cfa")
    cdbg = cfa_to_cdbg(coloured)
    dump_cdbg(cdbg, destination / "cdbg")
    node_features, node_names = node_feature_layer(cdbg, coloured, k=ctx.composition_k)
    cgt = cdbg_to_cgt(
        cdbg,
        node_features=node_features if node_names else None,
        node_feature_names=node_names,
        edge_feature_names=[],
    )
    assert_cgt_no_target_leak(cgt)
    assert_cgt_matches_cdbg(cgt, cdbg)
    dump_cgt(cgt, destination / "cgt")
    manifest = read_yaml(destination / "manifest.yaml")
    gold = _read_gold_labels(destination, gold_namespaces)
    extra: list[str] = []
    if ctx.composition_k != 4:
        extra.append(f"features\tkmer_k={ctx.composition_k}")
    if ctx.composition_n_clusters != 8:
        extra.append(f"composition\tn_clusters={ctx.composition_n_clusters}")
    return graph_identity(
        coloured,
        colourings=tuple(manifest["colourings"]),
        ground_truth=gold_identity_lines(gold),
        extra=extra,
    )


def _read_gold_labels(destination: Path, gold_namespaces: tuple[str, ...]):
    from metametro.bench.ground_truth import GoldLabels
    from metametro.tables import read_tsv

    gold = {}
    root = destination / "ground_truth"
    for name in gold_namespaces:
        node_path = root / f"{name}_nodes.tsv"
        if not node_path.exists():
            continue
        split = lambda cell: tuple(part for part in str(cell or "").split(",") if part)
        nodes = {row["node_id"]: split(row[name]) for row in read_tsv(node_path)[1]}
        edges = {row["edge_id"]: split(row[name]) for row in read_tsv(root / f"{name}_edges.tsv")[1]}
        values = tuple(row[name] for row in read_tsv(root / f"{name}_values.tsv")[1])
        gold[name] = GoldLabels(namespace=name, values=values, nodes=nodes, edges=edges)
    return gold


def _inprocess(
    spec: BenchSpec,
    destination: Path,
    colourings: tuple[str, ...] | None,
    classifiers: ClassifierInputs,
    *,
    requested: str,
    input_variant: str | None = None,
) -> BuildResult:
    ctx = classifiers.context(colourings)
    graph = PREPARE[spec.name](destination, ctx)
    from metametro.bench.sample_variants import HAND_BUILT_BUBBLE_BENCHES, apply_raw

    if input_variant == "raw":
        apply_raw(ctx)
    enrich = input_variant == "enriched" and spec.name in HAND_BUILT_BUBBLE_BENCHES
    made: Materialized = materialize(
        graph,
        destination,
        ctx,
        gold_namespaces=spec.gold_namespaces,
    )
    _finish_manifest(
        spec,
        destination,
        status="built",
        identity=made.identity,
        colourings=made.colourings,
        colourings_requested=colourings,
        requested=requested,
    )
    identity = made.identity
    if enrich:
        identity = _conditional_samples(destination, ctx, tuple(spec.gold_namespaces))
        write_identity(destination / "identity.sha256", identity)
        manifest = read_yaml(destination / "manifest.yaml")
        manifest["identity"] = identity
        write_yaml(destination / "manifest.yaml", manifest)
    if input_variant is not None:
        import hashlib

        # ``identity`` is the identity of the graph as written, including the
        # conditional sample layer painted above for enriched hand-built benches.
        payload = f"{identity}\ninput_variant\t{input_variant}\n"
        reads_file = destination / "reads" / "conditional_samples.fastq"
        if enrich and reads_file.is_file():
            payload += f"conditional_samples\t{hashlib.sha256(reads_file.read_bytes()).hexdigest()}\n"
        identity = hashlib.sha256(payload.encode("utf-8")).hexdigest()
        write_identity(destination / "identity.sha256", identity)
        manifest = read_yaml(destination / "manifest.yaml")
        manifest["identity"] = identity
        manifest["input_variant"] = input_variant
        write_yaml(destination / "manifest.yaml", manifest)
    return BuildResult(
        spec=spec,
        outdir=destination,
        identity=identity,
        colourings=made.colourings,
        status="built",
    )


def _community(
    spec: BenchSpec,
    destination: Path,
    colourings: tuple[str, ...] | None,
    classifiers: ClassifierInputs,
    *,
    execute: bool,
    requested: str,
) -> BuildResult:
    if execute:
        missing = check_ready(
            spec.name,
            kraken_db=classifiers.kraken_db,
            kraken_output=classifiers.kraken_output,
        )
        if missing:
            raise ContractError(missing)
    write_community_contract(spec, destination)
    if not execute:
        digest = contract_identity(destination)
        write_identity(destination / "identity.sha256", digest)
        _finish_manifest(
            spec,
            destination,
            status="contract",
            identity=digest,
            colourings=(),
            colourings_requested=colourings,
            requested=requested,
        )
        return BuildResult(
            spec=spec, outdir=destination, identity=digest, colourings=(), status="contract"
        )
    graph = _assemble_community(spec, destination)
    from metametro.bench.data.universal import ncbi_pipeline as pipe

    tools = pipe.log_tool_versions()
    ctx = _community_context(spec, destination, colourings, classifiers)
    made = materialize(graph, destination, ctx, gold_namespaces=spec.gold_namespaces)
    _finish_manifest(
        spec,
        destination,
        status="built",
        identity=made.identity,
        colourings=made.colourings,
        colourings_requested=colourings,
        requested=requested,
        tools=tools,
    )
    return BuildResult(
        spec=spec,
        outdir=destination,
        identity=made.identity,
        colourings=made.colourings,
        status="built",
    )


def _assemble_community(spec: BenchSpec, destination: Path):
    from metametro.bench.data.universal import ncbi_pipeline as pipe

    root = repo_root()
    pipe.configure(
        example=destination / "contract",
        work=destination / "work",
        root=root,
        graph_id=spec.name,
        score_rank=spec.score_rank,
        total_reads=spec.total_reads,
        report_path=assembly_report_path(spec, root),
        zip_name=f"ncbi_{spec.name}.zip",
    )
    if spec.parent:
        pipe.stage_download = lambda: _require_parent_fasta(spec, root)
    for stage in ("download", "layout", "simulate", "assemble"):
        getattr(pipe, f"stage_{stage}")()
    fastg = destination / "work" / "megahit" / "assembly.fastg"
    if not fastg.is_file() or fastg.stat().st_size == 0:
        raise ContractError([f"{spec.name} assembled no MEGAHIT FASTG"])
    k_dir = destination / "work" / "megahit" / "intermediate_contigs"
    names = [path.name for path in k_dir.iterdir()] if k_dir.is_dir() else []
    chosen = highest_megahit_contigs(names)
    if chosen is None:
        raise ContractError([f"{spec.name} has no MEGAHIT k-mer contig graph"])
    k_value = int(Path(chosen).name.split(".", 1)[0][1:])
    _install_classifier_library(spec, destination, root)
    _try_classifier_indexes(destination)
    return fastg_to_cfa(fastg, k=k_value, graph_id=spec.name)


def _install_classifier_library(spec: BenchSpec, destination: Path, root: Path) -> None:
    """Copy the full non-synonymous ``db`` FASTA set used to build classifiers."""
    rows = load_pairs(classifier_pin(spec) / "accessions.tsv")
    library = destination / "work" / "classifier_db"
    library.mkdir(parents=True, exist_ok=True)
    missing = []
    for row in rows:
        if row["role"] != "db":
            continue
        source = root / "data" / "raw" / "fasta" / f"{row['accession']}.fna"
        if not source.is_file() or source.stat().st_size == 0:
            missing.append(row["accession"])
            continue
        target = library / source.name
        if not target.is_file():
            shutil.copyfile(source, target)
    if missing:
        shown = ", ".join(missing[:8])
        if len(missing) > 8:
            shown += ", ..."
        raise ContractError([f"{spec.name} classifier library missing FASTA: {shown}"])


def _try_classifier_indexes(destination: Path) -> None:
    """Build Kraken2 and Kaiju indexes when those tools can run. Skip if they cannot."""
    from metametro.bench.data.universal import ncbi_pipeline as pipe

    kraken = shutil.which("kraken2")
    kaiju = shutil.which("kaiju")
    samovar = shutil.which("samovar")
    if kraken is None and kaiju is None:
        return
    if samovar is None:
        return
    try:
        pipe.stage_databases()
    except SystemExit:
        return


def _community_context(
    spec: BenchSpec,
    destination: Path,
    colourings: tuple[str, ...] | None,
    classifiers: ClassifierInputs,
) -> BuildContext:
    """Point colourings at classifier databases built from the full ``db`` set.

    A path given to ``build`` wins over the one found under ``work/``.
    """
    work = destination / "work"
    from metametro.contracts.classifiers import metax_db_ready

    kraken_db = work / "kraken_db"
    kaiju_db = work / "kaiju_db"
    metax_db = work / "metax_db"
    kraken_out = work / "classifier" / "contigs.kraken"
    kaiju_out = work / "classifier" / "contigs.kaiju"
    metax_out_gz = work / "classifier" / "contigs.metax.classify.txt.gz"
    metax_out_txt = work / "classifier" / "contigs.metax.classify.txt"
    metax_out = metax_out_gz if metax_out_gz.is_file() else (metax_out_txt if metax_out_txt.is_file() else None)
    return classifiers.context(
        colourings,
        work_dir=work,
        kraken_db=kraken_db if (kraken_db / "hash.k2d").is_file() else None,
        kaiju_db=kaiju_db if kaiju_db.is_dir() else None,
        metax_db=metax_db if metax_db_ready(metax_db) else None,
        kraken_output=kraken_out if kraken_out.is_file() else None,
        kaiju_output=kaiju_out if kaiju_out.is_file() else None,
        metax_output=metax_out,
    )


def assembly_report_path(spec: BenchSpec, root: Path) -> Path:
    """Return the NCBI assembly report of the community that downloaded the FASTA.

    A community with a ``parent`` reuses the parent's FASTA and never runs
    ``datasets``, so it reads the report of its first ancestor without a parent.
    """
    source = spec
    while source.parent:
        source = resolve(source.parent)
    return root / "data" / "raw" / f"{source.name}_assembly_data_report.jsonl"


def _require_parent_fasta(spec: BenchSpec, root: Path) -> None:
    pins_root = root / "src" / "metametro" / "bench" / "data" / "pins"
    pin_names: list[str] = [spec.name]
    ancestor = spec
    while ancestor.parent:
        ancestor = resolve(ancestor.parent)
        if ancestor.name not in pin_names:
            pin_names.append(ancestor.name)
    seen_acc: set[str] = set()
    missing = []
    for pin_name in pin_names:
        pin_file = pins_root / pin_name / "accessions.tsv"
        if not pin_file.is_file():
            continue
        for row in load_pairs(pin_file):
            acc = row["accession"]
            if acc in seen_acc:
                continue
            seen_acc.add(acc)
            path = root / "data" / "raw" / "fasta" / f"{acc}.fna"
            if not path.is_file() or path.stat().st_size == 0:
                missing.append(acc)
    if missing:
        shown = ", ".join(missing[:8])
        if len(missing) > 8:
            shown += ", ..."
        raise ContractError([f"{spec.name} reuses FASTA from {spec.parent}; missing {shown}"])
    report = assembly_report_path(spec, root)
    if not report.is_file():
        raise ContractError([f"{spec.name} needs {report.name}; build {spec.parent} first"])


def _external(
    spec: BenchSpec,
    destination: Path,
    colourings: tuple[str, ...] | None,
    classifiers: ClassifierInputs,
    *,
    execute: bool,
    gtfs: Path | None,
    requested: str,
) -> BuildResult:
    if execute:
        missing = check_ready(spec.name, gtfs=gtfs, kraken_db=classifiers.kraken_db, kraken_output=classifiers.kraken_output)
        if missing:
            raise ContractError(missing)
    write_external_contract(spec, destination)
    if not execute:
        digest = contract_identity(destination)
        write_identity(destination / "identity.sha256", digest)
        _finish_manifest(
            spec,
            destination,
            status="contract",
            identity=digest,
            colourings=(),
            colourings_requested=colourings,
            requested=requested,
        )
        return BuildResult(
            spec=spec, outdir=destination, identity=digest, colourings=(), status="contract"
        )
    if spec.name == "phage_species_5_hybrid":
        from metametro.bench.hybrid import run_phage_hybrid_assemblies, write_hybrid_ground_truth
        from metametro.contracts.assembly import _fasta_records
        from metametro.contracts.cross_assembly import colour_and_augment_by_assembly

        genomes = repo_root() / "data" / "raw" / "genomes"
        base_cfa, evidence_fa, truth_genomes, evidence_graph = run_phage_hybrid_assemblies(
            genomes_dir=genomes,
            work_dir=destination / "work",
            total_reads=spec.total_reads or 4000,
            k=spec.k or 21,
        )
        ev_seqs = {name: seq.upper() for name, seq in _fasta_records(evidence_fa)}
        cross_res = colour_and_augment_by_assembly(
            base_cfa,
            evidence_fa,
            backend="minimap2",
            work_dir=destination / "work",
            evidence_graph=evidence_graph,
        )
        ctx = classifiers.context(colourings, evidence_fasta=evidence_fa)

        def write_hybrid_gt(outdir: Path) -> None:
            write_hybrid_ground_truth(base_cfa, ev_seqs, truth_genomes, outdir)

        made = materialize(
            cross_res.coloured,
            destination,
            ctx,
            gold_namespaces=spec.gold_namespaces,
            before_identity=write_hybrid_gt,
        )
        # Emit augmented graph alongside coloured base ONT graph (#333 B2)
        aug_ctx = classifiers.context(("as_built",))
        materialize(
            cross_res.augmented,
            destination / "augmented",
            aug_ctx,
            gold_namespaces=spec.gold_namespaces,
        )
        _finish_manifest(
            spec,
            destination,
            status="built",
            identity=made.identity,
            colourings=made.colourings,
            colourings_requested=colourings,
            requested=requested,
        )
        return BuildResult(
            spec=spec,
            outdir=destination,
            identity=made.identity,
            colourings=made.colourings,
            status="built",
        )
    if spec.name.startswith("phage_species_5"):
        genomes = repo_root() / "data" / "raw" / "genomes"
        script = repo_root() / "scripts" / "phage_baseline.py"
        completed = subprocess.run(
            [
                sys.executable,
                str(script),
                "--genomes",
                str(genomes),
                "--work",
                str(destination / "work"),
                "--k",
                str(spec.k),
                "--total-reads",
                str(spec.total_reads),
                "--samovar",
                shutil.which("samovar") or "samovar",
                "--megahit",
                shutil.which("megahit") or "megahit",
            ],
            check=False,
        )
        if completed.returncode != 0:
            raise ContractError([f"phage baseline exited {completed.returncode}"])
        from metametro.formats.cfa.io import load_cfa

        coloured = destination / "work" / "coloured_cfa"
        if not coloured.is_dir():
            raise ContractError(["phage baseline did not write coloured_cfa"])
        from metametro.bench.phage_gold import (
            paint_phage_gold,
            phage_membership,
            write_taxon_membership,
            write_taxon_values,
        )

        graph = load_cfa(coloured)
        membership = phage_membership(graph, spec.name, genomes, spec.k)
        graph = paint_phage_gold(graph, spec.name, genomes, spec.k, membership=membership)
        found: dict[str, Path] = {}
        wants_kraken = colourings is None or "kraken2" in colourings
        if wants_kraken and classifiers.kraken_db is None and classifiers.kraken_output is None:
            from metametro.bench.kraken_pin import checked_kraken_pin

            pinned = checked_kraken_pin(spec.name, graph, destination / "work" / "classifier" / "nodes.fna")
            if pinned is not None:
                found["kraken_output"] = pinned
        ctx = classifiers.context(colourings, **found)
        from metametro.bench.bubble_gold import write_phage_bubbles

        def write_phage_ground_truth(outdir: Path) -> None:
            write_taxon_values(outdir, spec.name)
            write_taxon_membership(outdir, membership)
            if spec.name == "phage_species_5_x10":
                # phage_10: bubble gold from exact alignment of the nodes to the pinned genomes (#1176).
                from metametro.bench.bubble_gold import write_phage_bubbles_by_alignment
                from metametro.bench.phage_gold import pinned_genomes
                from metametro.contracts.assembly import load_genomes

                pinned = {genome.name for genome in pinned_genomes(spec.name)}
                write_phage_bubbles_by_alignment(outdir, genomes, pinned)
            else:
                write_phage_bubbles(outdir)

        made = materialize(
            graph,
            destination,
            ctx,
            gold_namespaces=spec.gold_namespaces,
            before_identity=write_phage_ground_truth,
        )
        _finish_manifest(
            spec,
            destination,
            status="built",
            identity=made.identity,
            colourings=made.colourings,
            colourings_requested=colourings,
            requested=requested,
        )
        return BuildResult(
            spec=spec,
            outdir=destination,
            identity=made.identity,
            colourings=made.colourings,
            status="built",
        )
    if spec.name == "roxel":
        require_programs(spec, ("Rscript",))
        from metametro.bench.data.universal.roxel import build_roxel_cfa

        graph = build_roxel_cfa(k=spec.k or 21)
        ctx = classifiers.context(colourings)
        made = materialize(graph, destination, ctx, gold_namespaces=spec.gold_namespaces)
        _finish_manifest(
            spec,
            destination,
            status="built",
            identity=made.identity,
            colourings=made.colourings,
            colourings_requested=colourings,
            requested=requested,
        )
        return BuildResult(
            spec=spec,
            outdir=destination,
            identity=made.identity,
            colourings=made.colourings,
            status="built",
        )
    if spec.name == "spb_ground_transit":
        if gtfs is None or not Path(gtfs).is_file():
            raise ContractError(["spb_ground_transit needs an existing GTFS zip passed as --gtfs"])
        script = repo_root() / "examples" / "spb_transit" / "build_cfa.py"
        staged = destination / "cfa_source"
        completed = subprocess.run(
            [sys.executable, str(script), "--gtfs", str(gtfs), "--out", str(staged), "--k", "21"],
            check=False,
        )
        if completed.returncode != 0:
            raise ContractError([f"GTFS CFA build exited {completed.returncode}"])
        from metametro.formats.cfa.io import load_cfa

        graph = load_cfa(staged)
        ctx = classifiers.context(colourings)
        made = materialize(graph, destination, ctx, gold_namespaces=spec.gold_namespaces)
        _finish_manifest(
            spec,
            destination,
            status="built",
            identity=made.identity,
            colourings=made.colourings,
            colourings_requested=colourings,
            requested=requested,
        )
        return BuildResult(
            spec=spec,
            outdir=destination,
            identity=made.identity,
            colourings=made.colourings,
            status="built",
        )
    raise ContractError([f"no executor for {spec.name}"])
