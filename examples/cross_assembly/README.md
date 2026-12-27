# Cross-assembly example (`#204`, `#333`)

Runs `colour_and_augment_by_assembly` on a synthetic 4-node ONT base graph and an Illumina evidence contig:

1. Produces both `data/coloured_cfa/` (topology-preserving gradient + `assembly_source` with `ont`/`both` only) and `data/augmented_cfa/` (extended topology with bridged edge and Illumina-only node).
2. Writes Graphviz DOT (`data/cross_assembly.dot`) and a standalone SVG visualization (`data/cross_assembly.svg`) coloured by `assembly_source` (`ont`, `both`, `illumina`).

```bash
python examples/cross_assembly/run.py
```
