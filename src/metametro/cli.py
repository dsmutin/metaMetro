"""Command-line entry for metametro."""

from __future__ import annotations

import argparse
import json
import sys

from metametro import __version__
from metametro.baseline import run_pipeline


def main(argv: list[str] | None = None) -> int:
    """Parse CLI arguments and run Contracts 1–7, ``benchbuild``, ``benchfetch``, or ``benchscore``."""
    args_in = list(sys.argv[1:] if argv is None else argv)
    if args_in and args_in[0] == "benchbuild":
        from metametro.bench.cli import main as benchbuild_main

        return benchbuild_main(args_in[1:])
    if args_in and args_in[0] == "benchfetch":
        from metametro.bench.fetch_cli import main as benchfetch_main

        return benchfetch_main(args_in[1:])
    if args_in and args_in[0] == "benchscore":
        from metametro.bench.score_cli import main as benchscore_main

        return benchscore_main(args_in[1:])
    parser = argparse.ArgumentParser(
        prog="metametro",
        description="Metagenomic assembly totally coloured graph representations (Contracts 1–7)",
        epilog="Subcommands: benchbuild, benchfetch, benchscore (see `metametro <subcommand> --help`)",
    )
    parser.add_argument("--version", action="store_true", help="print version and exit")
    parser.add_argument(
        "-i",
        "--input",
        default=None,
        help="optional genome FASTA directory, reads directory, or FASTQ file (default: in-process mock)",
    )
    parser.add_argument("--k", type=int, default=8, help="k-mer size for Contract 2 DBG (default: 8)")
    parser.add_argument("--epochs", type=int, default=5, help="training epochs for Contract 7 DS (default: 5)")
    parser.add_argument("--seed", type=int, default=1, help="random seed for Contracts 1 and 7 (default: 1)")
    parser.add_argument("-o", "--output", default="-", help="output path or - for stdout")
    args = parser.parse_args(args_in)
    if args.version:
        print(__version__)
        return 0
    result = run_pipeline(args.input, k=args.k, epochs=args.epochs, seed=args.seed)
    text = json.dumps(result, indent=2)
    if args.output in {"", "-"}:
        print(text)
    else:
        with open(args.output, "w", encoding="utf-8") as handle:
            handle.write(text + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
