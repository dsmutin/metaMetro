"""``metametro benchscore`` command: contig F1 + AMBER genome-binning scores."""

from __future__ import annotations

import argparse
from pathlib import Path

from metametro.bench.scoring.assembly_binning.universal.amber import score_bench_binning


def main(argv: list[str] | None = None) -> int:
    """Score binning predictions on a benchmark directory with ``ground_truth/``."""
    parser = argparse.ArgumentParser(
        prog="metametro benchscore",
        description="Compute contig F1 and AMBER genome-binning metrics on a bench with ground_truth/.",
    )
    parser.add_argument("bench_dir", type=Path, help="path to a built benchmark directory with cdbg/ and ground_truth/")
    parser.add_argument("-o", "--output", type=Path, required=True, help="output directory for metrics.tsv and AMBER files")
    parser.add_argument("--bins", type=Path, default=None, help="optional 2-column or CAMI binning TSV (defaults to CDBG colour namespace)")
    parser.add_argument("--namespace", default="composition", help="CDBG colour namespace used as predicted bins when --bins is omitted (default: composition)")
    parser.add_argument("--label", default="metametro", help="tool label passed to AMBER and written to metrics.tsv")
    args = parser.parse_args(argv)
    scores = score_bench_binning(
        args.bench_dir,
        output=args.output,
        bins_tsv=args.bins,
        namespace=args.namespace,
        label=args.label,
    )
    metrics_path = args.output / "metrics.tsv"
    print(metrics_path.read_text(encoding="utf-8"), end="")
    return 0 if scores else 1
