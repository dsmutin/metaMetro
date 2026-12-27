# Assembly-on-assembly validation (#205, #297, #333)

## Hybrid benchmark and pipeline

- **Benchmark (`#297`):** `phage_species_5_hybrid` — five RefSeq T-phages (T1, T3, T4, T5, T7; same accession pin as `phage_species_5`) with dual `ont` SE (metaFlye, 4,000 reads, base GFA `graph_before_rr.gfa` with fallback `assembly_graph.gfa`) and `illumina` PE (MEGAHIT, 4,000 reads, `final.contigs.fa`) libraries and shared `ground_truth/` (`node_to_genome.tsv`, `contig_to_genome.tsv`).
- **Pipeline (`#307`–`#333`):** `align_evidence` (primary-only chains with secondary hits kept tagged via `secondary_alignments`) → `colour_by_evidence_assembly_with_bridges` (`evidence_support`, `evidence_group`, `evidence_edge` with `max_confirm_gap` tolerance, `evidence_span_count`, and `BridgeCandidate` list) → `augment_cfa` (insert nodes for large gaps, overlap-verified bridges, FASTG/GFA evidence edges, `source_id`, `supporting_contigs`, Contract 3a provenance) → `paint_assembly_source` (`assembly_source` on nodes and edges) → `render_cross_assembly_dot`.
- **Dual outputs (`#333`):** `colour_and_augment_by_assembly` returns `CrossAssemblyResult(coloured, augmented, bridges, alignment)` and can emit both `coloured_cfa/` and `augmented_cfa/` (`output_mode="separate"`) or replace in place (`output_mode="replace"`). See `examples/cross_assembly/run.py` for a runnable example emitting DOT and SVG.
- **Scorer (`#205`):** `src/metametro/bench/scoring/assembly/universal/cross_assembly.py::score_cross_assembly` maps noisy ONT unitigs (~5% substitution/indel error rate) via k-mer seed alignment (or `ground_truth/node_to_genome.tsv`), measuring bridge precision/chimeric rate, chimeric rate stratified by `evidence_span_count`, genome coverage gain, unitig N50, `evidence_support` bin accuracy, `evidence_identity` vs ONT error MAE, `evidence_group` pairwise precision/recall, and confirmed base-edge precision.

## Box tool status and reproducible metrics

On this execution box, `samovar` is installed (`/workspace/samovar/bin/samovar`), while `flye`, `megahit`, and `minimap2` are **not installed** (`check_ready("phage_species_5_hybrid")` explicitly reports all missing binaries). Therefore, no real Flye + MEGAHIT assembly was executed on this box; all numbers below come from a reproducible synthetic 300 bp ONT (~5% substitution error) + Illumina fixture recorded in [docs/benchmarks/cross-assembly-metrics.tsv](benchmarks/cross-assembly-metrics.tsv):

| Run | Mode | Base / Aug Nodes | Base / Aug Edges | Bridge Precision | Chimeric Rate | Base / Aug Genome Cov | Cov Gain | Base / Aug Unitig N50 | `evidence_group` P / R | Confirmed Edge Prec |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `ont_5pct_baseline` | Baseline (ONT-only, ~5% error) | 3 / 3 | 1 / 1 | 1.0000 | 0.0000 | 0.7258 / 0.7258 | +0.0000 | 120 / 120 | 1.0000 / 0.0000 | 1.0000 |
| `ont_5pct_plus_illumina` | Augmented (ONT ~5% + Illumina) | 3 / 4 | 1 / 2 | 1.0000 | 0.0000 | 0.7258 / 0.9677 | +0.2419 | 120 / 180 | 1.0000 / 1.0000 | 1.0000 |
| `clean_exact_fixture` | Augmented (exact `kmer_containment`) | 3 / 4 | 1 / 2 | 1.0000 | 0.0000 | 0.7258 / 0.9677 | +0.2419 | 120 / 180 | 1.0000 / 1.0000 | 1.0000 |

## Limitations and open research items

- **Small community scope:** `phage_species_5_hybrid` covers five T-phages (~40–169 kb each) and is intended as a fast, deterministic regression bench rather than a high-complexity metagenome stress test.
- **Tool availability:** Full end-to-end execution of `metametro benchbuild phage_species_5_hybrid` requires `samovar`, `flye`, `megahit`, `megahit_toolkit`, and `minimap2` on `PATH` plus the pinned five-phage genomes (`metametro benchfetch phage_species_5_hybrid`).
- **Repeats & chimeras:** Secondary minimap2 alignments are retained (`--secondary=yes`, tagged via `is_primary`) and returned separately by `secondary_alignments`; primary-only chains prevent repeat hits from creating false bridges, and higher `min_span_count` thresholds trade recall for lower chimeric bridge rates.
- **Open design choices deferred to dedicated research tasks:**
  - Base Flye graph choice (`graph_before_rr.gfa` vs final `assembly_graph.gfa`): see `#319`.
  - Alternative continuous gradients (`evidence_identity`, `evidence_depth` vs default `evidence_cov_frac`): see `#322`.
  - Output layout (side-by-side augmented graph vs replacing ONT graph in `cfa/`/`cdbg/`/`cgt/`): see `#331`.
