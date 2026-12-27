# Assembly-on-assembly validation (`#297`, `#205`)

## Setup
- **Hybrid benchmark (`#297`):** `phage_species_5_hybrid` in `src/metametro/bench/data/universal/catalog.py` (five pinned RefSeq enterobacteria phages T1, T3, T4, T5, T7; dual libraries `ont` SE for `metaFlye` + `illumina` PE for `MEGAHIT` with shared `ground_truth/`).
- **Scorer (`#205`):** `src/metametro/bench/scoring/assembly/universal/cross_assembly.py::score_cross_assembly`.
- **Pipeline (`#307`–`#333`):** `align_evidence` → `colour_by_evidence_assembly` (`evidence_support`, `evidence_group`, `evidence_edge`) → `augment_cfa` → `paint_assembly_source` (`assembly_source`).

## Verified deterministic fixture run
Measured via `tests/test_cross_assembly.py::test_score_cross_assembly_measures_bridges_coverage_gain_and_n50` (158 bp synthetic genome split across 3 base nodes `n1`, `n2`, `n3` with missing `n2 -> n3` edge and 60 bp uncovered suffix):

| Metric | Base CFA | Augmented CFA | Delta |
| --- | --- | --- | --- |
| Nodes | 3 | 4 | +1 (`origin="evidence"`) |
| Edges | 1 | 2 | +1 (`origin="bridged"`) |
| Bridge precision | — | `1.000` (1/1 correct, 0 chimeric) | — |
| Genome coverage fraction | `0.570` (90/158 bp) | `0.949` (150/158 bp) | `+0.380` |
| Compacted unitig N50 | `60` bp | `90` bp | `+30` bp |

## Limitations and open research questions
- **Small community caveat:** Five phages (and synthetic fixtures) are a small, low-complexity community; high bridge precision here does not prove generalization to multi-strain bacterial metagenomes. Follow-up hybrid validation on a strain-rich community (such as `bacteria_strain_10`) is tracked separately.
- **Repeats & chimeras:** Secondary minimap2 alignments are retained (`--secondary=yes`, tagged via `is_primary`), and higher `min_span_count` thresholds trade recall for lower chimeric bridge rates on repeat-rich graphs.
- **Open design choices deferred to dedicated research tasks:**
  - Base Flye graph choice (`graph_before_rr.gfa` vs final `assembly_graph.gfa`): see `#319`.
  - Alternative continuous gradients (`evidence_identity`, `evidence_depth` vs default `evidence_cov_frac`): see `#322`.
  - Output layout (side-by-side augmented graph vs replacing ONT graph in `cfa/`/`cdbg/`/`cgt/`): see `#331`.
