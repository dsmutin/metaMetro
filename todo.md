# metametro features

Check a box only after mandatory tests pass.

## Completed (merged on `main`)

- [x] Baseline CLI and pipeline (`status=baseline`)
- [x] CFA, CDBG, and CGT schemas, validators, and IO
- [x] CFA → CDBG compaction with CFA mapping
- [x] CDBG → CGT CSR tensor and PyG edge-index adapter
- [x] Colouring by vertex read depth and edge (k+1)-mer density 2
- [x] Unstranded colouring: a read and its reverse complement cover the same node
- [x] Contract 7 NumPy GCN that keeps dense id → CFA id
- [x] Bubble fixture and chain compaction fixture
- [x] MEGAHIT intermediate graph: `contig2fastg` FASTG → CFA with edge orientation
- [x] Branch, join, and bubble counts on an oriented CFA
- [x] Ground-transit CFA (`spb_ground_transit`) and Roxel street CFA (`roxel`)
- [x] Faceted CFA colouring figure (`cfa-viz`): non-members stay with NA colour
- [x] Conda environment (`environment.yml`), optional PyG environment (`environment-pyg.yml`), and `recipe/meta.yaml`
- [x] Benchmark registry (`metametro benchbuild`), canonical identities, `gold.sha256` integrity checks, and target-leakage guards
- [x] `phage10-solve` CI job: canonical `phage_10` identity, `gold.sha256`, and pinned metaMalevich solve verification
- [x] `manifest.yaml` records `colourings_requested` and MetaMetro version/commit (`#1216`)
- [x] `metametro.bench.check_ready(name)` pre-flight checks wired into `build(execute=True)` (`#1180`)
- [x] `run_ds` mandatory integration test with `load_bench_gold_cgt` labels (`#1184`)
- [x] Clean agent skill files (`code-review`, `debug`) without broken template links (`#1167`)
- [x] Three-layer benchmark documentation (`Features`, `Colours`, `Gold`) in `docs/benchmarks.md` (`#1183`)
- [x] Configurable `composition_k` and `composition_n_clusters` in `build()` and `benchbuild` (`#316`)
- [x] `ColouringPolicy` split/merge contract and pluggable merge strategy registry (`#327`)
- [x] GFA `dp`/`KC` coverage tag parsing and `coverage` quantile colouring (`#242`)
- [x] Shannon sequence `entropy` quantile colouring registered before `decaying` (`#278`)
- [x] `edge_average` edge colouring (`average` and `intersection` modes, non-gold only) (`#315`)
- [x] Document `SOLVE_IDENTITIES` pin source and reject unknown colouring sets in `scripts/check_phage10_solve.py` (`#1282`, PR #5)
- [x] `edge_decaying` edge colouring reusing `decaying_distributions` (`#202`, PR #6)
- [x] `create-bench` skill (`#197`, PR #7)
- [x] Document why `examples/graph_states`, `examples/roxel`, and `examples/spb_transit` are excluded from `full-tests` (`#209`, PR #8)

## Open / in review

- [ ] Build a new example benchmark (`#197`, second part), waiting on decisions about pair count (50 or 25), rank (genus or family), and bioinfo tools

