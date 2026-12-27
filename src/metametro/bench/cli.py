"""``metametro benchbuild`` command."""

from __future__ import annotations

import argparse
from pathlib import Path

from metametro.bench.build import build, build_all
from metametro.bench.registry import list_specs, resolve


def main(argv: list[str] | None = None) -> int:
    """Build one benchmark, or list the registry."""
    parser = argparse.ArgumentParser(
        prog="metametro benchbuild",
        description="Download or construct a benchmark and write CFA, CDBG, and CGT.",
    )
    parser.add_argument("name", nargs="?", help="benchmark name")
    parser.add_argument("--all", action="store_true", help="build every registered benchmark")
    parser.add_argument("--list", action="store_true", help="list benchmarks and exit")
    parser.add_argument(
        "--list-colourings",
        action="store_true",
        help="list registered colourings and exit",
    )
    parser.add_argument(
        "--execute",
        action="store_true",
        help=(
            "with --all, also download and assemble community and external benchmarks; "
            "ignored for a single benchmark, which downloads and assembles unless --contract-only"
        ),
    )
    parser.add_argument("--outdir", type=Path, default=None, help="output directory (default: data/bench/...)")
    parser.add_argument(
        "--colouring",
        action="append",
        default=None,
        help="colouring to apply; repeat for several. Default: every colouring that can run",
    )
    parser.add_argument(
        "--contract-only",
        action="store_true",
        help="write the pin and abundance table, and do not download or assemble",
    )
    parser.add_argument("--gtfs", type=Path, default=None, help="GTFS zip for spb_ground_transit")
    parser.add_argument("--kraken-db", type=Path, default=None, help="Kraken2 database directory")
    parser.add_argument("--kraken-output", type=Path, default=None, help="existing Kraken2 output for the graph nodes")
    parser.add_argument("--kaiju-db", type=Path, default=None, help="Kaiju database directory")
    parser.add_argument("--kaiju-output", type=Path, default=None, help="existing Kaiju output for the graph nodes")
    parser.add_argument("--metax-db", type=Path, default=None, help="Metax database directory or metadata file")
    parser.add_argument("--metax-dmp-dir", type=Path, default=None, help="NCBI taxonomy dump directory for Metax")
    parser.add_argument("--metax-output", type=Path, default=None, help="existing Metax classification output for the graph nodes")
    parser.add_argument("--composition-k", type=int, default=None, help="k-mer size for composition_kmeans and CGT node features (default: 4)")
    parser.add_argument("--composition-n-clusters", type=int, default=None, help="number of clusters for composition_kmeans (default: 8)")
    parser.add_argument("--edge-colouring-mode", choices=("average", "intersection"), default=None, help="mode for edge_average and edge_decaying colourings (default: average)")
    parser.add_argument("--edge-colouring-threshold", type=float, default=None, help="threshold in (0, 1] for edge_average and edge_decaying colourings (default: 0.5)")
    parser.add_argument("--evidence-fasta", type=Path, default=None, help="evidence assembly FASTA for evidence_assembly colouring (#317)")
    parser.add_argument("--evidence-paf", type=Path, default=None, help="precomputed evidence-on-base PAF for evidence_assembly colouring (#317)")
    parser.add_argument(
        "--input-variant",
        choices=("raw", "enriched"),
        default=None,
        help=(
            "synthetic benchmarks only: raw keeps only the generated coverage, enriched adds the "
            "sample layer from synthetic reads (conditional samples on hand-built bubble_* benches)"
        ),
    )
    args = parser.parse_args(argv)
    classifiers = {
        "kraken_db": args.kraken_db,
        "kraken_output": args.kraken_output,
        "kaiju_db": args.kaiju_db,
        "kaiju_output": args.kaiju_output,
        "metax_db": args.metax_db,
        "metax_dmp_dir": args.metax_dmp_dir,
        "metax_output": args.metax_output,
        "composition_k": args.composition_k,
        "composition_n_clusters": args.composition_n_clusters,
        "edge_colouring_mode": args.edge_colouring_mode,
        "edge_colouring_threshold": args.edge_colouring_threshold,
        "evidence_fasta": args.evidence_fasta,
        "evidence_paf": args.evidence_paf,
    }
    if args.list_colourings:
        from metametro.bench.colourings import listed_colourings

        for name, namespace, auto in listed_colourings():
            flag = "auto" if auto else "explicit"
            print(f"{name}\t{namespace or '-'}\t{flag}")
        return 0
    if args.all and args.name:
        parser.error("--all does not take a benchmark name")
    if args.all and args.outdir is not None:
        parser.error("--all writes each benchmark under data/bench")
    if args.all and args.input_variant is not None:
        parser.error("--all does not take --input-variant")
    if args.all and args.colouring:
        parser.error("--all does not take --colouring; it applies every colouring that can run")
    if args.all:
        results = build_all(
            execute=args.execute and not args.contract_only, gtfs=args.gtfs, **classifiers
        )
        failed = [item for item in results if item.status not in {"built", "contract", "present"}]
        for item in results:
            print(f"{item.spec.name}\t{item.status}\t{item.outdir}")
        return 1 if failed else 0
    if args.list or not args.name:
        for spec in list_specs():
            aliases = ""
            if spec.legacy_names:
                aliases = " (was " + ", ".join(spec.legacy_names) + ")"
            print(f"{spec.name}\t{spec.assembler}\t{spec.properties}\t{spec.summary}{aliases}")
        return 0 if args.list or not args.name else 2
    colourings = tuple(args.colouring) if args.colouring else None
    resolve(args.name)
    result = build(
        args.name,
        outdir=args.outdir,
        colourings=colourings,
        execute=not args.contract_only,
        gtfs=args.gtfs,
        input_variant=args.input_variant,
        **classifiers,
    )
    print(f"bench\t{result.spec.name}")
    print(f"status\t{result.status}")
    print(f"outdir\t{result.outdir}")
    print(f"colourings\t{','.join(result.colourings)}")
    print(f"identity\t{result.identity}")
    return 0
