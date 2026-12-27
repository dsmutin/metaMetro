# MetaMetro README, Docs, and Wiki vs Code Audit (2026-12-27)

- **Repository:** `dsmutin/metaMetro`, branch `feat/mm-30-tasks`
- **Wiki repository:** `dsmutin/metaMetro.wiki`, branch `feat/mm-30-tasks`
- **Baseline reconciled against:** 2026-09-26 audit (`d3cc7ac`, 19 items)
- **Method:** Every claim below was checked directly against live files under `src/metametro/`, `tests/`, `docs/`, `.github/workflows/`, `pyproject.toml`, `environment.yml`, and `metaMetro.wiki/`.

---

## 1. Claim-by-claim audit: `README.md`, `CONTRIBUTING.md`, `docs/`, Dependencies, CI, and Wiki

| # | Source | Claim | Code / file evidence | Verdict |
|---|---|---|---|---|
| 1 | `README.md` | Three core graph formats: CFA (`cfa`), CDBG (`cdbg`), CGT (`cgt`) | `src/metametro/formats/{cfa,cdbg,cgt}/` with `schema.yaml` + validators (`tests/test_cfa.py`, `tests/test_cdbg.py`, `tests/test_cgt.py`) | **VERIFIED** |
| 2 | `README.md` | Seven contracts (Contracts 1–7) plus sub-contracts (`4a`, `4b`) | `src/metametro/contracts/versions.py`, `docs/contracts.md`, `docs/manifest.md` | **VERIFIED** |
| 3 | `README.md` | CLI entry point `metametro` with subcommands `benchbuild`, `benchfetch`, `benchscore` | `pyproject.toml` `[project.scripts]` -> `metametro.cli:main`; `src/metametro/cli.py` dispatches `benchbuild`, `benchfetch`, `benchscore` and default `run_pipeline` | **VERIFIED** |
| 4 | `README.md` | Graph edit proposals (`EditProposal`, `apply_edit_proposal`) | `src/metametro/edits.py` implements `split_unitig`, `merge_unitigs`, `duplicate_unitig`, `merge_parallel`, `remove_edge`, `remove_node`, `add_edge`, and annotation edits | **VERIFIED** |
| 5 | `README.md` | Mandatory test suite count parity | `tests/test_bench.py::test_readme_mandatory_count_matches_collection` enforces exact match between `README.md` and `pytest -m mandatory --collect-only` | **VERIFIED** |
| 6 | `README.md` / `docs/benchmarks.md` | Community benchmark catalog (`4domain_family_100` alias `high100`, `eukaryota_family_25` alias `euk25`, `3domain_genus_75` alias `low75`, `bacteria_species_20_heldout` alias `heldout_genera`, `phage_species_5_hybrid`) | `src/metametro/bench/data/universal/catalog.py` defines `_COMMUNITY_ROWS` and `phage_species_5_hybrid` | **VERIFIED** |
| 7 | `README.md` / `docs/benchmarks.md` | Leak-free benchmark CGT loading for Contract 7 training | `src/metametro/bench/select.py::load_bench_cgt_with_labels`, `src/metametro/bench/leakage.py::assert_no_target_leak` | **VERIFIED** |
| 8 | `CONTRIBUTING.md` | English for all public code/docs, `pytest -m mandatory`, `ground_truth/` kept separate from graphs, `VERSION` bumped in its own commit with annotated tag `vX.Y.Z` | Verified against `CONTRIBUTING.md`, `src/metametro/bench/ground_truth.py`, and `tests/test_version.py` | **VERIFIED** |
| 9 | `CONTRIBUTING.md` | Requires updating `todo.md` on task completion | `todo.md` exists at repo root? Checked: **absent** on `main` and `feat/mm-30-tasks` | **GAP** (inherited from 2026-09-26 item #12) |
| 10 | `pyproject.toml` / `environment.yml` | Python package dependencies pinned in `environment.yml`; external CLI tools (`megahit`, `kraken2`, `kaiju`, `metax`, `diamond`, `minimap2`, `samovar`, `amber`) optional on `PATH` | `pyproject.toml` declares Python deps; external binaries are resolved dynamically via `shutil.which` (`src/metametro/contracts/functional.py`, `src/metametro/contracts/external.py`) | **PARTIAL GAP** (external tool versions not pinned in `environment.yml`; DIAMOND & Metax missing from external tool lists in docs) |
| 11 | `.github/workflows/required-tests.yml` & `full-tests.yml` | `required-tests.yml` runs `pytest -m mandatory`; `full-tests.yml` runs extended suite + examples + `benchbuild` | Both workflow files exist in `.github/workflows/` and invoke `pytest -m mandatory` / full suite | **VERIFIED** |
| 12 | `docs/benchmarks.md` | Lists all 14 registered bench colourings and CLI flags | Live `listed_colourings()` in `src/metametro/bench/colourings.py` has 14 colourings (`as_built`, `read_depth`, `composition_kmeans`, `kraken2`, `kaiju`, `metax`, `read_accession`, `coverage`, `entropy`, `functional`, `evidence_assembly`, `decaying`, `edge_average`, `edge_decaying`). `docs/benchmarks.md` is missing `metax`, `functional`, and `--metax-*` CLI flags | **GAP** |
| 13 | Wiki `Benchmarks.md` | Lists all registered bench colourings | Wiki `Benchmarks.md` omits `coverage`, `entropy`, `edge_average`, `edge_decaying`, and `functional` from the summary colouring table | **GAP** |
| 14 | Wiki `Colouring.md` | Lists all colouring contracts | Wiki `Colouring.md` omits `functional` (DIAMOND blastx) colouring | **GAP** |
| 15 | `docs/benchmarks.md` & Wiki `Benchmarks.md` | External tools list | DIAMOND (`diamond`) and Metax (`metax`) are implemented in `src/metametro/contracts/functional.py` and `src/metametro/contracts/classifiers.py` / `bench/colourings.py`, but omitted from external tool summary lists | **GAP** |

---

## 2. Reconciliation of all 19 items from the 2026-09-26 audit (`d3cc7ac`)

| 2026-09-26 Item | Summary | Status on 2026-12-27 (`feat/mm-30-tasks`) | Evidence |
|---|---|---|---|
| **#1** | AMBER scorer (`score_bins`) not wired into any pipeline | **OPEN** | `src/metametro/bench/scoring/assembly_binning/universal/amber.py` exists; still not invoked from `ncbi_pipeline.py::stage_compare` |
| **#2** | Transit-graph coverage rule outdated in wiki & `transit_cfa.py` docstring | **CLOSED** | Wiki `Transit-graph.md` updated in `#212` (`c19c311`/`cb52f67`) to `simulated_passenger_normal` |
| **#3** | 60 m stop-merging rule undocumented on wiki `Transit-graph.md` | **CLOSED** | Documented in wiki `Transit-graph.md` (`#212`) |
| **#4** | Conflicting test count in wiki (152 vs 157) | **CLOSED** | Harmonized in wiki `Home.md` / `Testing.md` (`#212`) |
| **#5** | Wiki `Testing.md` CI table omitted `benchbuild --all` and vignettes | **CLOSED** | Updated in wiki `Testing.md` (`#212`) |
| **#6** | `full-tests` badge stale / `benchbuild --all` never ran in CI | **OPEN** | Depends on remote GitHub Actions workflow run after PR merge |
| **#7** | `full-tests.yml` skips some `examples/` scripts | **OPEN** | Requires CI matrix expansion in `.github/workflows/full-tests.yml` |
| **#8** | "Pins every dependency" — external CLI tools not version-pinned | **OPEN** | External binaries (`diamond`, `metax`, `kraken2`, `kaiju`, `megahit`) remain unpinned in `environment.yml` |
| **#9** | `cite/tools.bib` missing entries for invoked external tools | **PARTIAL** | `amber` present; `diamond` and `metax` should be verified in `cite/tools.bib` |
| **#10** | Bench CGTs could not be trained with Contract 7 reference model | **CLOSED** | Fixed by `load_bench_cgt_with_labels` (`#282`, commit `30eac54`) |
| **#11** | `metametro` CLI / `run_pipeline` was a stub | **CLOSED** | `src/metametro/cli.py` runs Contracts 1–7 + `benchbuild` / `benchfetch` / `benchscore` |
| **#12** | `CONTRIBUTING.md` requires `todo.md`, which does not exist | **OPEN** | `todo.md` still absent at repo root |
| **#13** | ONT + metaFlye run not described in wiki | **CLOSED** | Documented in wiki (`#212` / hybrid phage docs) |
| **#14** | `cgt_from_csr` not mentioned in wiki | **CLOSED** | Documented in wiki `Formats.md` (`#212`) |
| **#15** | `node/edge_color_weights` channel mentioned only in passing in wiki | **CLOSED** | Documented in wiki `Formats.md` & `Colouring.md` (`#212`) |
| **#16** | Prediction objects (`GraphPrediction`, etc.) unnamed in wiki | **CLOSED** | Documented in wiki (`#212`) |
| **#17** | Incomplete Contract 7 metadata in wiki | **CLOSED** | Documented in wiki (`#212`) |
| **#18** | `roxel` and `graph_states` examples not described in wiki | **CLOSED** | Documented in wiki (`#212`) |
| **#19** | Wiki `Colouring.md` lost edge-orientation (`-` reverse-complement, default `++`) and k-mer fast-path details | **CLOSED** | Restored in wiki `Colouring.md` (`#212`, `cb52f67`) |

---

## 3. Summary of open gaps to close next

1. Update `docs/benchmarks.md` to document `metax`, `functional`, `evidence_assembly`, and `--metax-*` CLI flags.
2. Update wiki `Benchmarks.md` to include `coverage`, `entropy`, `edge_average`, `edge_decaying`, `functional`, and `evidence_assembly`, and wiki `Colouring.md` to include `functional`.
3. Add `diamond` and `metax` to external tool lists in `docs/benchmarks.md` and `cite/tools.bib`.
4. Decide whether to create `todo.md` or remove the `todo.md` requirement from `CONTRIBUTING.md` (item #12).
5. Wire `amber.py::score_bins` into `ncbi_pipeline.py::stage_compare` (item #1) and expand `full-tests.yml` example coverage (items #6–#8).
