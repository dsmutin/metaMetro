# MetaMetro README, Docs, and Wiki Audit — 2026-12-27 (#223)

- **Code repository:** `/workspace/repos/metaMetro` (branch `feat/mm-30-tasks`, audited after R3 commits `4ae1236`, `e0dc4fc`, `8709353`)
- **Wiki repository:** `/workspace/repos/metaMetro.wiki` (branch `feat/mm-30-tasks` @ `e7cd91b`)
- **Live mandatory test collection:** `pytest -m mandatory --collect-only -q` = **415** tests (412 passed, 3 skipped; matches `README.md:112`, enforced by `tests/test_version.py:21` `test_readme_mandatory_count_matches_collection`)
- **Previous audit reconciled:** 19-item gap list from 2026-09-26 (`/home/box/knowledge/metametro/replies/cami-readme-gaps.md`, audited against `d3cc7ac` / wiki `1796491`)

---

## 1. Claim-by-Claim Verification

### A. `README.md`

| # | Location | Claim | Live Code / Disk Evidence | Verdict |
| --- | --- | --- | --- | --- |
| 1 | `README.md:10–28` | Three canonical formats: CFA, CDBG, CGT | Implemented in `src/metametro/formats/{cfa,cdbg,cgt}/` with schema 1.0 validators and `schema.yaml` files | **VERIFIED** |
| 2 | `README.md:32–40` | "Seven contracts, in order" (Contracts 1–7); colouring lists read depth, composition k-means, Kraken2, Kaiju, Metax, functional (DIAMOND), `evidence_assembly`, decaying leakage, and set ops `replace`/`merge`/`intersect`/`subtract` | `CONTRACTS` in `src/metametro/contracts/`, `listed_colourings()` in `src/metametro/bench/colourings.py:144` (14 methods), set ops in `src/metametro/contracts/colouring.py`. *(Note: sub-contracts `3a`, `4a`, `4b` are documented in `docs/contracts.md:63,119,132`, not claimed in `README.md:32`; `README.md:36` explicitly describes Contract 3a (`augment_cfa`).)* | **VERIFIED** |
| 3 | `README.md:69` | "`environment.yml` sets `PYTHONPATH=src` and pins every Python dependency." | `environment.yml` sets `PYTHONPATH: src` and pins Python/NumPy/PyYAML/pytest versions; scope is accurately narrowed to Python dependencies | **VERIFIED** |
| 4 | `README.md:71` | External tools list (unpinned): MEGAHIT (`megahit_toolkit`), Flye, Kraken2, Kaiju, minimap2, NCBI `datasets`, Samovar, AMBER (`v2.0.17-beta`), `Rscript` (`sf`, `sfnetworks`, `tidygraph`) | **DIAMOND** (used by `functional` colouring, #303) and **Metax** (used by `metax` colouring) are omitted from this list | **GAP** |
| 5 | `README.md:85–89` | Runnable examples: `mock_pipeline`, `cgt_ml`, `cdbg_annotation`, `edit_proposal`, `cross_assembly` | All five `examples/*/run.py` files exist on disk and execute cleanly | **VERIFIED** |
| 6 | `README.md:92` | `metametro` CLI (and `examples/toy/run.py`) runs Contracts 1–7 end-to-end and emits JSON with `status`, `ok`, `input_path`, `contracts`, `stages`, `ds_backend` | Implemented in `src/metametro/cli.py` (`a2c79f0`); `scripts/phage_baseline.py` and `docs/baseline-run.md` exist | **VERIFIED** |
| 7 | `README.md:94–102` | `metametro benchbuild` (`--list`, `--list-colourings`, `--all`, `bubble_strain_2`, `phage_10`) and `metametro benchfetch phage_10` | CLI subcommands implemented in `src/metametro/bench/cli.py` and `src/metametro/bench/fetch_cli.py` | **VERIFIED** |
| 8 | `README.md:108–112` | "The mandatory marker selects 415 tests." Three optional tests (PyG, BubbleBlower, NCBI phage fetch). AMBER runs via `metametro benchscore <bench_dir> --output <out_dir>` calling `amber.py` (`v2.0.17-beta`) | `pytest -m mandatory --collect-only -q` collects 415 tests (checked by `tests/test_version.py:21` `test_readme_mandatory_count_matches_collection`); `src/metametro/bench/score_cli.py` (`bf271c3`) wires `score_bench_binning` -> `amber.score_bins` | **VERIFIED** |

### B. `CONTRIBUTING.md`, Packaging, and CI Workflows

| # | Location | Claim | Live Code / Disk Evidence | Verdict |
| --- | --- | --- | --- | --- |
| 9 | `CONTRIBUTING.md:48` | `examples/roxel`, `examples/spb_transit`, and `examples/graph_states` have no `run.py` and are intentionally excluded from full CI | Matches `.github/workflows/full-tests.yml:55–57` (`165f65d`) | **VERIFIED** |
| 10 | `CONTRIBUTING.md:55–57` | Feature checklist tracked in `todo.md` | `todo.md` **exists** on `main` and `feat/mm-30-tasks` (restored in `c28c2cf`, updated in `ba0688f`) | **VERIFIED** |
| 11 | `pyproject.toml`, `environment.yml` | Single console script `metametro` (`metametro.cli:main`, with `benchbuild`/`benchfetch`/`benchscore` subcommands); Python runtime deps in `environment.yml` (`pyproject.toml` has no `[project].dependencies` section) | Verified in `pyproject.toml` and `environment.yml` | **VERIFIED** |
| 12 | `.github/workflows/required-tests.yml`, `full-tests.yml` | `required-tests.yml` runs mandatory pytest; `full-tests.yml` runs `benchbuild --all`, examples, and extended checks with documented exclusions at lines 54–57 | Verified directly in both workflow files | **VERIFIED** |

### C. `docs/*.md` and `cite/tools.bib`

| # | Location | Claim | Live Code / Disk Evidence | Verdict |
| --- | --- | --- | --- | --- |
| 13 | `docs/formats.md:1–261` | Documents CFA (including colour weights and colouring classes), CDBG (schema 1.0 compaction, annotation sidecar), CGT, edit proposals, PyG adapter, shared fixtures, and `augment_cfa` (#304) | Matches `src/metametro/formats/{cfa,cdbg,cgt}/`, `contracts/color_weights.py`, `contracts/colouring_classes.py`, `contracts/cross_assembly.py` | **VERIFIED** |
| 14 | `docs/contracts.md:1–231` | Documents Contracts 1–7, sub-contracts `3a` (`:63`), `4b` (`:119`), `4a` (`:132`), repeat unrolling (`duplicate_unitig`, `merge_parallel`, `:154`), colour filter, edit proposals, end-to-end CLI (`:209`), and functional colouring (`#303`, `:231`) | All referenced functions and contracts exist in `src/metametro/contracts/` and `src/metametro/converters/` | **VERIFIED** |
| 15 | `docs/implementation.md:47–76` | Module map for Contracts 1–7, explicit non-goals, and test suite overview | Matches `src/metametro/` and `tests/` | **VERIFIED** |
| 16 | `docs/implementation.md:78–95` | External tools table (`:78–95`) lists Samovar, MEGAHIT, `megahit_toolkit`, Flye, minimap2, NCBI `datasets`, Kraken2, Kaiju, Metax (`:90`), AMBER, `Rscript`, PyG; line 95 states `cite/tools.bib` has no entry for Flye | **Two gaps:** (1) **DIAMOND** is missing from the External tools table; (2) line 95 is stale on **Flye** (`@article{kolmogorov2020metaflye}` is now in `cite/tools.bib:69`) | **GAP** |
| 17 | `docs/manifest.md:1–110` | Draft architecture manifest covering colourings, adapter/colouring classes (`#1278`/`#1354`), persistent colour structure, and Dec 14 2026 decisions | Explicitly marked "(draft)" / "proposal for review"; `colouring_classes.tsv` implementation matches `src/metametro/contracts/colouring_classes.py` | **VERIFIED** |
| 18 | `docs/benchmarks.md:46–56` | Registered colourings table | Omits `metax`, `functional`, and `evidence_assembly`; `decaying` (`:51`) does not mention `metax` | **GAP** |
| 19 | `docs/benchmarks.md:188–209` | Pinned community benchmark catalog including `eukaryota_family_25` (`euk25`, 20000000 reads), `4domain_family_100` (`high100`), `3domain_genus_75` (`low75`), `bacteria_species_20_heldout` (`heldout_genera`), `phage_species_5_hybrid` | Matches `src/metametro/bench/data/universal/catalog.py` (after `4ae1236` fixed `eukaryota_family_25` to `20000000 reads`) | **VERIFIED** |
| 20 | `docs/benchmarks.md:295` | Feature importance (`#198`) truth tables (`ground_truth/` or `scoring_truth/`), gold/sentinel exclusion, contig aliases, read-bench mapping, CGT class-name inference | Matches `src/metametro/bench/scoring/feature_importance/universal/colour_importance.py` (updated in `8709353`) | **VERIFIED** |
| 21 | `cite/tools.bib:1–78` | BibTeX citations for external tools | Contains 8 entries: `li2015megahit`, `gourle2019insilicoseq`, `meyer2018amber`, `fey2019pyg`, `wood2019kraken2`, `menzel2016kaiju`, `li2018minimap2`, `kolmogorov2020metaflye`. **Missing:** DIAMOND, Metax, Samovar, and R `sf`/`sfnetworks`/`tidygraph` | **PARTIAL** |

### D. `metaMetro.wiki/*.md` (audited at `e7cd91b`)

| # | Location | Claim | Live Code / Disk Evidence | Verdict |
| --- | --- | --- | --- | --- |
| 22 | Wiki `Installation.md:49–64` | External tools table lists Samovar, MEGAHIT, Flye, Kraken2, Kaiju, Metax (`:60`), minimap2, NCBI `datasets`, AMBER | **DIAMOND** is missing from the table (Metax is present at line 60) | **GAP** |
| 23 | Wiki `Formats.md:1–180` | CFA, CDBG, CGT, `cgt_from_csr` (`:150`), edit proposals, PyG adapter, shared fixtures, `augment_cfa` (#304) | Matches code and `docs/formats.md` | **VERIFIED** |
| 24 | Wiki `Contracts.md:1–130` | Contracts 1–7, sub-contracts `3a`, `4a`, `4b`, repeat unrolling (`#1108`), prediction objects | Matches code and `docs/contracts.md` | **VERIFIED** |
| 25 | Wiki `Colouring.md:11–22, 104–106` | Summary table of colourings (`:11–22`) and dedicated section `Functional annotation colouring (functional, #303)` (`:104–106`) | `functional` **is** documented at lines 104–106, but is missing from the summary table at lines 11–22 | **PARTIAL** |
| 26 | Wiki `Benchmarks.md:28–35, 69, 83` | Colourings summary table (`:28–35`), `eukaryota_family_25` (`:69`, 4-column row, 20000000 reads), `benchscore` AMBER (`:106–108`), `phage_species_5_hybrid` | Colourings table (`:28–35`) omits `coverage`, `entropy`, `edge_average`, `edge_decaying`, and `functional` | **GAP** |
| 27 | Wiki `Testing.md:1–50` & `Examples.md` | Test tiers, CI table, and `examples/` directories (`examples/cross_assembly` added in `13f5057` brings total to 9; wiki `Examples.md` lists 8 and omits `examples/cross_assembly`) | Matches workflows; 1 example missing from wiki `Examples.md` | **GAP** |

---

## 2. Reconciliation with the 2026-09-26 Audit (19 Items)

Source: `/home/box/knowledge/metametro/replies/cami-readme-gaps.md` (originally audited against code `d3cc7ac` and wiki `1796491`).

| # | 2026-09-26 Finding | Status | Verified Closing Commit / Live Evidence |
| --- | --- | --- | --- |
| 1 | AMBER scorer not wired into any pipeline | **CLOSED** | Code `bf271c3`: `metametro benchscore` (`src/metametro/bench/score_cli.py`) calls `score_bench_binning` -> `amber.score_bins`; documented in `README.md:112` and wiki `Benchmarks.md:106–108` |
| 2 | Transit graph coverage wiki & docstring stale | **CLOSED** | Wiki `db69f2b` ("Describe simulated passenger coverage on Transit graph") |
| 3 | 60 m stop merging missing on wiki `Transit-graph` | **CLOSED** | Wiki `5458cd1` ("Document same-name stop merging within 60 m on Transit graph") |
| 4 | Contradictory wiki test count (152 vs 157) | **CLOSED** | Wiki `5ff992b` ("Point to the README and pytest for the mandatory test count") |
| 5 | Wiki `Testing` CI table missing `benchbuild --all` & vignettes | **CLOSED** | Wiki `49e5410` ("Match the CI table on Testing to the workflows") |
| 6 | `full-tests` badge / CI run status on GitHub | **OPEN** | External GitHub Actions badge status cannot be verified offline from local git |
| 7 | `full-tests` skips some `examples/` | **CLOSED** | Code `165f65d`: exclusions of `examples/roxel`, `examples/spb_transit`, and `examples/graph_states` are explicitly documented as intentional in `.github/workflows/full-tests.yml:55–57` and `CONTRIBUTING.md:48` |
| 8 | "Pins every dependency" — external CLI tools unpinned | **PARTIAL** | Code `d92182f` narrowed `README.md:69` to "pins every Python dependency"; external CLI tools listed at `README.md:71` remain unpinned |
| 9 | `cite/tools.bib` missing entries for invoked tools | **PARTIAL** | Verified on disk: `cite/tools.bib` has 8 entries (MEGAHIT, InSilicoSeq, AMBER, PyG, Kraken2, Kaiju, minimap2, metaFlye); **DIAMOND, Metax, Samovar, and R `sf`/`sfnetworks`/`tidygraph`** still have no entry |
| 10 | Bench CGTs cannot be trained with Contract 7 | **CLOSED** | Code `30eac54` (#282): `load_bench_cgt_with_labels` in `src/metametro/bench/select.py` |
| 11 | `metametro` CLI / `run_pipeline` is a stub | **CLOSED** | Code `a2c79f0` (#290): implements Contracts 1–7 end-to-end in `run_pipeline` and `metametro` CLI |
| 12 | `CONTRIBUTING.md` requires `todo.md` which is absent | **CLOSED** | Code `c28c2cf` (#250, updated `ba0688f`): `todo.md` exists on `main` and `feat/mm-30-tasks` |
| 13 | ONT + metaFlye run missing from wiki | **CLOSED** | Wiki `dc0ee78` (#562): adds `ONT-metaFlye-run.md` and links from Home/Sidebar |
| 14 | `cgt_from_csr` omitted from wiki | **CLOSED** | Wiki `a83c927` (#563): documents `cgt_from_csr` in `Formats.md` and `Contracts.md` |
| 15 | `node/edge_color_weights` channel only mentioned in passing in wiki | **CLOSED** | Wiki `6f0f852` / `5c2dc35`: documented colour weight channel in wiki `Formats.md` and `Colouring.md` |
| 16 | Prediction objects unnamed in wiki | **CLOSED** | Wiki `273c528`: documents `GraphPrediction`, `predictions_from_ds`, and `edge_prediction` in `Contracts.md` |
| 17 | Incomplete Contract 7 metadata in wiki | **CLOSED** | Wiki `ed42900`: added complete Contract 7 metadata fields |
| 18 | `roxel` and `graph_states` examples missing from wiki | **PARTIAL** | Wiki `1ef4369` (#567): adds `Examples.md` covering 8 of 9 `examples/` directories (`examples/cross_assembly` added in `13f5057` not yet added to wiki `Examples.md`) |
| 19 | Wiki `Colouring.md` lost edge-orientation rule and T-phage chain numbers | **CLOSED** | Wiki `db8eb0f` restored edge-orientation rule; `cb52f67` restored T-phage chain numbers (`c19c311` added cross-link) |

---

## 3. Genuine Open Documentation Gaps Summary

1. **External tools lists missing DIAMOND (and Metax in README):**
   - `README.md:71`: missing **DIAMOND** and **Metax**.
   - `docs/implementation.md:78–95`: missing **DIAMOND** (Metax is listed at line 90); line 95 also still claims Flye has no entry in `cite/tools.bib` although `kolmogorov2020metaflye` is now at `cite/tools.bib:69`.
   - Wiki `Installation.md:49–64`: missing **DIAMOND** (Metax is listed at line 60).
2. **Colouring summary tables lagging new methods:**
   - `docs/benchmarks.md:46–56`: missing `metax`, `functional`, and `evidence_assembly` (and `decaying` at line 51 omits `metax`).
   - Wiki `Benchmarks.md:28–35`: missing `coverage`, `entropy`, `edge_average`, `edge_decaying`, and `functional`.
   - Wiki `Colouring.md:11–22`: missing `functional` in the summary table (the full `functional` section is present at lines 104–106).
3. **Citations (`cite/tools.bib`):** missing BibTeX entries for **DIAMOND**, **Metax**, **Samovar**, and the R packages `sf`/`sfnetworks`/`tidygraph`.
4. **External CI badge (2026-09-26 item #6):** `full-tests` badge status on GitHub requires online verification after branch merge.
