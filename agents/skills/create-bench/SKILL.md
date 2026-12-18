---
name: create-bench
description: >-
  Create a new MetaMetro benchmark from requirements and in-repo analogues:
  gather and validate an NCBI accession pin, register the benchmark in the
  catalog and registry, update documentation, and verify contract-only and full
  builds. Use when the user asks to add or design a new MetaMetro benchmark.
disable-model-invocation: true
---

# Create Bench

## Purpose

Design, pin, register, document, and verify a new MetaMetro benchmark inside `src/metametro/bench/`, following `agents/rules/benchmarks.mdc` and `docs/benchmarks.md`.

Never invent accessions, sequences, taxids, graph identities, or build metrics. Never leak ground truth into features or colour layers. Never run `git push`.

## Checklist

```
Create Bench:
- [ ] Phase 1: Clarify scope, naming, and analogues
- [ ] Phase 2: Build and validate the genome pin (NCBI datasets)
- [ ] Phase 3: Register the benchmark in catalog, registry, and docs
- [ ] Phase 4: Verify --contract-only build, full build, and pytest
```

## Phase 1: Clarify scope, naming, and analogues

Before touching any file, inspect the existing benchmarks in:

- `src/metametro/bench/registry.py` (`SPECS`, `resolve`, legacy aliases)
- `src/metametro/bench/spec.py` (`BenchSpec`)
- `src/metametro/bench/data/universal/catalog.py` (`_COMMUNITY_ROWS`, `community_specs`, `external_specs`)
- `src/metametro/bench/data/pins/<bench_name>/accessions.tsv`
- `src/metametro/bench/data/universal/ncbi_pipeline.py` and `community.py`
- `docs/benchmarks.md`

Confirm or resolve these design choices with the user if they are ambiguous:

1. **Naming convention**: `<domains>_<rank>_<pairs>[_half][_x10]` (for example, `4domain_family_100`, `3domain_genus_75_half`), plus any legacy alias if requested.
2. **Pair count semantics**: clarify whether "N genomes" means `N` `sim`/`db` pairs (`2N` assemblies) or `N` simulated genomes (`N/2` pairs, or `N` pairs when each pair has 1 `sim` + 1 `db`).
3. **Scoring rank**: `species`, `genus`, or `family`.
4. **Parent bench (for `_half` / `_x10` variants)**: a derived community reuses its parent's FASTA and `data/raw/<parent>_assembly_data_report.jsonl`, and a `_half` bench builds its Kraken2/Kaiju database from the parent pin's full `db` set.
5. **Read budget and coverage**: estimate total genome size across the simulated set and check expected coverage (`total_reads * read_length / total_sim_bp`) before committing to `total_reads`.

### Eukaryote and large-genome pitfalls

When the benchmark includes eukaryotic genomes (for example, modelled on the 25 eukaryotic fungi/protist pairs in `4domain_family_100`, RefSeq reference, `Chromosome` / `Complete Genome`):

- **Coverage**: 50 eukaryotic genomes can exceed 1 Gb. With `100_000` paired fragments, mean coverage drops to ~0.01–0.03x and MEGAHIT produces an empty or severely fragmented graph. Either raise `total_reads` appropriately or bound genome size (and check the tail of the lognormal abundance distribution with `sigma=1.5` so low-abundance genomes are not invisible).
- **Compute and memory**: Kraken2/Kaiju database construction, InSilicoSeq (`iss`), and MEGAHIT memory/runtime grow sharply with eukaryotic genome size. Note also that Kaiju's 6-frame protein translation on eukaryotes is noisy; document expected classifier behaviour rather than hiding it.
- **FASTA composition**: `datasets download genome` may include organelle contigs (mitochondria/plastids) and unplaced scaffolds. Decide explicitly whether to keep or filter them and record the decision.
- **Validation assumptions**: `_validate_genomes` in `src/metametro/bench/data/universal/ncbi_pipeline.py` checks that `organism_name` starts with the requested `genus` and that `sim` and `db` assemblies in each pair have distinct sequence digests. Verify this holds for every pinned eukaryotic taxon before running the full pipeline.

## Phase 2: Build and validate the genome pin

There is no pre-packaged pin-generator script in the repository; assemble the pin directly from NCBI `datasets summary genome` output and verify every row:

1. Query NCBI with `datasets summary genome taxon ... --reference --assembly-level complete,chromosome` (or the requested RefSeq/level filter).
2. Create `src/metametro/bench/data/pins/<bench_name>/accessions.tsv` with the exact column schema used by existing community pins (`4domain_family_100/accessions.tsv`):
   `pair_id`, `role` (`sim` or `db`), `domain`, `family`, `family_taxid`, `genus`, `genus_taxid`, `species_taxid`, `accession`, `organism_name`, `tax_id`, `strain`, `refseq_category`, `total_sequence_length`, `assembly_level`, `pair_mode`, `note`.
3. Validate the pin fail-early:
   - Every `pair_id` has one `sim` and one `db` row (or matches the parent subset rules for `_half`).
   - All `accession` values are versioned (`GCF_...` / `GCA_...`) and unique.
   - `sim` and `db` species/taxids satisfy the pair design (held-out partner at the target rank).
   - `load_pairs` in `src/metametro/bench/data/universal/community.py` parses the file without error.

## Phase 3: Register the benchmark in catalog, registry, and docs

1. **Catalog**: add the tuple `(name, legacy, pairs, domains, rank, reads, parent)` to `_COMMUNITY_ROWS` in `src/metametro/bench/data/universal/catalog.py` (or add an entry to `external_specs()` / in-process builders if the bench is not an NCBI community).
2. **Pipeline**: verify `src/metametro/bench/data/universal/ncbi_pipeline.py` handles the new bench without hardcoded bench names (`_write_data_reports` is parametrized by `GRAPH_ID`, `EXAMPLE`, and `WORK`; only add bench-specific notes if genuinely needed).
3. **Documentation**: add the new benchmark row to `docs/benchmarks.md` (name, legacy alias, design summary, and gold namespaces if non-default).
4. **Tests**: ensure registry/catalog tests cover the new benchmark and update the mandatory test count in `README.md` if any new mandatory tests are added.

## Phase 4: Verify builds and tests

Run verification in order and stop on the first failure:

1. List check:
   ```bash
   metametro benchbuild --list
   ```
2. Contract-only build (must be deterministic across two runs into fresh directories):
   ```bash
   metametro benchbuild <bench_name> --contract-only --outdir /tmp/<bench_name>_c1
   metametro benchbuild <bench_name> --contract-only --outdir /tmp/<bench_name>_c2
   ```
   Confirm `identity.sha256` matches across both runs and no graph is fabricated.
3. Full build (requires `datasets`, `megahit`, `iss`, and optional `kraken2`/`kaiju` on `PATH`):
   ```bash
   metametro benchbuild <bench_name> --outdir /tmp/<bench_name>_full
   ```
   Confirm the assembled CFA/CDBG/CGT graphs are non-empty and meaningful (not collapsed by low coverage), `ground_truth/` holds all gold labels, `assert_no_target_leak` passes, and `work/download/acquisition_report.md` and `dataset-audit.md` reflect `<bench_name>`.
4. Test suite:
   ```bash
   python -m pytest -m mandatory -q
   python -m pytest -q
   ```

## Execution Rules

- Documentation and skill text must be in English.
- Fail early on missing tools, missing paths, or invalid accessions; never mock or fabricate a benchmark graph, taxonomy label, or metric.
- Never hard-code machine-local paths.
- Keep `ground_truth/` strictly separated from features and colour layers (`agents/rules/benchmarks.mdc`).
- Do not run `git push`.

## Return contract

Report back with:

- Benchmark name, legacy alias (if any), scoring rank, pair count, and read budget.
- Exact files added or modified (`accessions.tsv`, `catalog.py`, `docs/benchmarks.md`, tests).
- Verification results: `--contract-only` identity hash, full-build graph summary (node/edge counts, or explicit statement if bioinfo tools were unavailable in the current environment), and `pytest` counts.
- Any open design questions or follow-up items.

## Coordination

- Do not create benchmarks outside `dsmutin/metaMetro`.
- Follow `CONTRIBUTING.md` for version bumps, tagging, and PR review before merging into `main`.
