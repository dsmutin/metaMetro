# Assembly-on-assembly validation (#205, #297, #333)

## Hybrid benchmark and pipeline

- **Benchmark (#297):** phage_species_5_hybrid — five RefSeq T-phages (T1, T3, T4, T5, T7; same accession pin as phage_species_5) with dual ont SE (metaFlye, 4,000 reads, base GFA 20-repeat/graph_before_rr.gfa with fallback graph_before_rr.gfa, then assembly_graph.gfa) and illumina PE (MEGAHIT, 4,000 reads, final.contigs.fa plus the contig2fastg FASTG loaded as evidence_graph) libraries and shared ground_truth/ (node_to_genome.tsv, contig_to_genome.tsv).
- **Hybrid builder (#297):** src/metametro/bench/hybrid.py calls the installed Samovar as samovar generate --genome_dir <dir> --output_dir <out> --n_samples 1 --total_reads <n> --host_fraction 0 --seed 42 --reads_generator <ont|iss> --autoimport 0 (flags checked against samovar generate --help), then runs bash <out>/.generate/generate.sh and reads the FASTQ files from <out>/initial/. Because CAMISIM (--reads_generator ont) needs a numeric taxid, the ONT library uses copies of the pinned genomes whose headers carry the pinned taxid:<n> (the pinned files are unchanged). MEGAHIT final.contigs.fa is exported with megahit_toolkit contig2fastg <k> final.contigs.fa > final.contigs.fastg (k parsed from the first >k<N>_ header), loaded with fastg_to_cfa, and passed as evidence_graph to colour_and_augment_by_assembly from benchbuild, so edges between new evidence nodes are transferred.
- **Pipeline (#307–#333):** align_evidence (primary-only chains with secondary hits kept tagged via secondary_alignments) → colour_by_evidence_assembly_with_bridges (evidence_support, evidence_group, evidence_edge with max_confirm_gap tolerance, evidence_span_count, and BridgeCandidate list) → augment_cfa (insert nodes for large gaps, overlap-verified bridges, FASTG/GFA evidence edges, source_id, supporting_contigs, Contract 3a provenance) → paint_assembly_source (assembly_source on nodes and edges) → render_cross_assembly_dot.
- **Dual outputs (#333):** colour_and_augment_by_assembly returns CrossAssemblyResult(coloured, augmented, bridges, alignment) and can emit both coloured_cfa/ and augmented_cfa/ (output_mode="separate") or replace in place (output_mode="replace"). benchbuild phage_species_5_hybrid writes the coloured base ONT graph and augmented/. See examples/cross_assembly/run.py for a runnable example emitting DOT and SVG.
- **Scorer (#205):** src/metametro/bench/scoring/assembly/universal/cross_assembly.py::score_cross_assembly maps noisy ONT unitigs (~5% substitution/indel error rate) via k-mer seed alignment (or ground_truth/node_to_genome.tsv), measuring bridge precision/chimeric rate, chimeric rate stratified by evidence_span_count, genome coverage gain, unitig N50, evidence_support bin accuracy (a supported node counts as correct only when its true genome is the true genome of a supporting evidence contig, taken from evidence_sequences or from evidence-origin nodes), evidence_identity vs ONT error MAE, evidence_group pairwise precision/recall, and confirmed base-edge precision.

## Box tool status and reproducible metrics

The hybrid builder (#297) is fixed and its Samovar calls were verified against the installed Samovar: both samovar generate invocations (ONT with staged taxid headers, Illumina) exit 0 and write .generate/generate.sh. The full phage_species_5_hybrid execution still awaits flye, megahit, megahit_toolkit, and minimap2 on this box (none is on PATH), and CAMISIM for the ONT library; in addition, the Samovar launcher and the generated generate.sh call samovar _runtime-env, which fails here because the Samovar install config points to a missing interpreter (/home/box/miniforge/envs/samovar/bin/python). Therefore no real Flye + MEGAHIT assembly was executed, and the numbers below come from the deterministic synthetic fixture built by scripts/cross_assembly_metrics.py and recorded in [docs/benchmarks/cross-assembly-metrics.tsv](benchmarks/cross-assembly-metrics.tsv).

Reproduce the table from the repository root (tests/test_cross_assembly.py checks byte-for-byte equality with the committed file):

    python scripts/cross_assembly_metrics.py
    python scripts/cross_assembly_metrics.py --output /tmp/cross-assembly-metrics.tsv

The fixture is one 310 bp truth genome, three 60 bp ONT base nodes with a deterministic ~5% substitution error (every 20th base), one ONT base edge n1 → n2, and one clean Illumina contig spanning the genome, aligned with the kmer_containment backend (k=15). The baseline row scores the ONT-only base graph against itself. With ~5% ONT error, kmer_containment covers only part of each base node (evidence_cov_frac 0.32, support bin mid), and the unaligned contig pieces are added as evidence nodes.

| Run | Mode | Base / Aug Nodes | Base / Aug Edges | Bridge Precision | Chimeric Rate | Base / Aug Genome Cov | Cov Gain | Base / Aug Unitig N50 | evidence_group P / R | Confirmed Edge Prec | Support Bin Acc (mid / high) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| ont_5pct_baseline | Baseline (ONT-only, ~5% error) | 3 / 3 | 1 / 1 | 1.0000 | 0.0000 | 0.5806 / 0.5806 | +0.0000 | 120 / 120 | 1.0000 / 0.0000 | 1.0000 | NA / NA |
| ont_5pct_plus_illumina | Augmented (ONT ~5% + Illumina) | 3 / 6 | 1 / 3 | 1.0000 | 0.0000 | 0.5806 / 1.0000 | +0.4194 | 120 / 261 | 1.0000 / 1.0000 | 1.0000 | 1.0000 / NA |
| clean_exact_fixture | Augmented (exact, kmer_containment) | 3 / 4 | 1 / 2 | 1.0000 | 0.0000 | 0.5806 / 0.7419 | +0.1613 | 120 / 180 | 1.0000 / 1.0000 | 1.0000 | NA / 1.0000 |

The tool_status column of the TSV records which external tools were on PATH when the script ran (samovar present; flye, megahit, megahit_toolkit, minimap2 absent).

## Limitations and open research items

- **Small community scope:** phage_species_5_hybrid covers five T-phages (~40–169 kb each) and is intended as a fast, deterministic regression bench rather than a high-complexity metagenome stress test.
- **Tool availability:** Full end-to-end execution of metametro benchbuild phage_species_5_hybrid requires samovar (with a working install config), flye, megahit, megahit_toolkit, and minimap2 on PATH, CAMISIM for --reads_generator ont, plus the pinned five-phage genomes (metametro benchfetch phage_species_5_hybrid).
- **Repeats & chimeras:** Secondary minimap2 alignments are retained (--secondary=yes, tagged via is_primary) and returned separately by secondary_alignments; primary-only chains prevent repeat hits from creating false bridges, and higher min_span_count thresholds trade recall for lower chimeric bridge rates.
- **Open design choices deferred to dedicated research tasks:**
  - Base Flye graph choice (graph_before_rr.gfa vs final assembly_graph.gfa): see #319.
  - Alternative continuous gradients (evidence_identity, evidence_depth vs default evidence_cov_frac): see #322.
  - Output layout (side-by-side augmented graph vs replacing ONT graph in cfa/cdbg/cgt/): see #331.
