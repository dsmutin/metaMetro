---
name: do-bench
description: >-
  Run an external bioinformatics or graph-learning tool (assembler, classifier,
  binner, or GNN solver) against existing MetaMetro benchmarks and score its
  outputs with MetaMetro's standard scorers alongside built-in baselines. Use
  when the user asks to benchmark or evaluate an external tool on MetaMetro
  benchmarks. Distinct from any external @do workflow skill.
disable-model-invocation: true
---

# Do Bench

## Purpose

Evaluate an external tool (assembler, taxonomic classifier, binner, or graph model) on one or more existing MetaMetro benchmarks using the same non-leaking inputs and standard scorers (`src/metametro/bench/scoring/*/universal/`) as built-in baselines.

Never fabricate scores, fallback metrics, or predictions. Never read `ground_truth/` during tool inference. Never run `git push`.

## Checklist

```
Do Bench:
- [ ] Phase 1: Select benchmark(s), verify tool binary, and lock evaluation scope
- [ ] Phase 2: Run the external tool on non-gold benchmark inputs
- [ ] Phase 3: Convert outputs to GraphPrediction / standard tables and score
- [ ] Phase 4: Save comparison metrics alongside built-in methods and report
```

## Phase 1: Select benchmark(s) and verify tool

1. List available benchmarks:
   ```bash
   metametro benchbuild --list
   ```
   Inspect `src/metametro/bench/registry.py` and `docs/benchmarks.md` for each benchmark's task type (`assembly`, `assembly_binning`, `profiling`, or `cgt_ml`) and `gold_namespaces`.
2. Fail early if the external tool binary or required database is missing (`shutil.which` / explicit path check). Record exact tool name, version, and CLI arguments.
3. Confirm the target benchmark directory exists (or build it first with `metametro benchbuild <name> --outdir <dir>`). Verify `ground_truth/` exists before scoring and `assert_no_target_leak` passes on `cfa/` and `cdbg/`.

## Phase 2: Run the external tool on non-gold inputs

1. Feed the external tool **only** non-gold inputs:
   - Reads (`reads/`), assembly graph (`cfa/` or `cdbg/`), or tensor (`load_bench_cgt(outdir)`).
   - Never pass `ground_truth/` or any namespace listed in `manifest.yaml` `gold_namespaces` to the tool.
2. Run inside an isolated work subdirectory (`<outdir>/external/<tool_name>/`) and capture stdout, stderr, exit code, and wall-clock runtime.
3. If the tool exits non-zero or produces an empty output file, stop immediately and report the exact failure; do not impute zeros.

## Phase 3: Convert outputs and score

1. Map predictions to the standard MetaMetro representation:
   - Node/edge classification or binning: `GraphPrediction` (`src/metametro/formats/cgt/predictions.py`).
   - Assembly contigs: FASTA passed to `src/metametro/bench/scoring/assembly/universal/lengths.py`.
   - Contig binning / taxonomic assignment: `src/metametro/bench/scoring/assembly_binning/universal/contig_f1.py`.
   - Community profiling: `src/metametro/bench/scoring/profiling/universal/abundance.py`.
2. Score using the exact same scorer function and ground-truth tables (`ground_truth/`) used by `stage_compare` in `src/metametro/bench/data/universal/ncbi_pipeline.py`.
3. Verify that missing ground truth or mismatched node/contig ids raise an explicit `ContractError` / `ValueError`.

## Phase 4: Save comparison metrics and report

1. Write the tool's metrics TSV next to built-in method metrics (e.g. `<outdir>/external/<tool_name>/metrics.tsv` and updated `<outdir>/work/comparison.tsv` when comparing against `stage_compare` outputs).
2. Run `python -m pytest -m mandatory` if any repository helper or test was modified.

## Execution Rules

- All documentation and skill text must be in English.
- Fail early on missing binaries, missing benchmark directories, missing `ground_truth/`, or empty tool outputs.
- Never hard-code machine-local paths inside repository code or skills.
- Keep `ground_truth/` strictly separated from inference inputs (`agents/rules/benchmarks.mdc`).
- Do not run `git push`.

## Return contract

Report back with:

- External tool name, version, command line, and benchmark(s) evaluated.
- Exact paths of saved prediction and metrics files (`metrics.tsv` / `comparison.tsv`).
- Side-by-side table of external tool metrics vs built-in baseline metrics (every number verified from the saved files).
- Any failures, skipped benchmarks, or coverage gaps.

## Coordination

- For designing or adding a new benchmark, use `@create-bench`.
- For independent auditing of a scoring change, use `@code-review`.

## Verified demonstration

A real end-to-end demonstration comparing external `kraken2` (v2.17.2, `k2_viral_20261022` database) against MetaMetro's built-in `metametro-ds` and `composition_kmeans` baselines on the same `phage_species_5_x10` benchmark (903 labelled unitigs, `assert_no_target_leak(cfa)` verified, scored with `metametro.bench.scoring.assembly_binning.universal.contig_f1.contig_f1` and species-level `node_accuracy`) is recorded in `docs/benchmarks/do-bench-demo-metrics.tsv`:

- Command: `kraken2 --db <k2_viral_20261022> --threads 4 --output <outdir>/external/kraken2/unitigs.kraken --report <outdir>/external/kraken2/unitigs.kreport <bench>/cdbg/unitigs.fna` (taxids rolled up to species rank via `nodes.dmp`).
- Side-by-side results on `phage_species_5_x10` (903 labelled unitigs): `kraken2` (species-rank rollup via `nodes.dmp`) `contig_f1=0.5260`, `node_accuracy=0.5260` (475/903; raw unrolled taxid `contig_f1=0.6058`); `metametro-ds` (`epochs=10`) `contig_f1=0.5437`, `node_accuracy=0.5437` (491/903; default `epochs=40` reaches `0.6047`); `composition_kmeans` `contig_f1=0.5161`.
