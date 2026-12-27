# MetaMetro README, Docs & Wiki vs Code Audit (2026-12-27, #223)

## Scope & Metadata
- **Repository:** `dsmutin/metaMetro`
- **Base `main`:** `6f7bc69` (`v0.41.0`)
- **Audited sprint branch:** `feat/mm-30-tasks` (at `aaa6fdd` prior to this commit)
- **Previous audit baseline:** `/home/box/knowledge/metametro/replies/cami-readme-gaps.md` (2026-09-26, `#212`)
- **Mandatory test command:** `pytest -m mandatory` — 399 collected (`test_readme_mandatory_count_matches_collection` enforces README parity)
- **CI workflows:** `.github/workflows/required-tests.yml`, `.github/workflows/full-tests.yml`

## Claim Verification Table

| # | Document & Section | Claim | Code & Test Evidence | Verdict | Delta vs 2026-09-26 Audit |
| --- | --- | --- | --- | --- | --- |
| 1 | `README.md` / `docs/contracts.md` | Ten versioned contracts in `CONTRACTS` (`1.0`), including `augment_cfa` and `edge_colouring` | `src/metametro/contracts/versions.py`, `tests/test_contracts.py` | `implemented` | Expanded (`#253`, `#304`) |
| 2 | `README.md` / `docs/formats.md` | CFA 1.0, CDBG 1.0, CGT 1.0 schemas, sidecar annotations, `color_weights` | `src/metametro/formats/{cfa,cdbg,cgt}/`, `tests/test_formats.py`, `tests/test_annotations.py` | `implemented` | Confirmed + `#304` evidence columns documented |
| 3 | `docs/contracts.md` / wiki `Colouring.md` | Colouring registry: `as_built`, `read_depth`, `composition_kmeans`, `kraken2`, `kaiju`, `metax`, `functional`, `coverage`, `entropy`, `decaying`, `edge_average`, `edge_decaying` | `src/metametro/bench/colourings.py`, `src/metametro/contracts/functional.py`, `tests/test_colour_methods.py`, `tests/test_functional.py` | `implemented` | Closed `#212`, `#253`, `#303`, `#1380` |
| 4 | `README.md` / `docs/benchmarks.md` | Benchmarks including `4domain_family_100` (`4dom100`), `eukaryota_family_25` (`euk25`), `load_bench_cgt_with_labels`, universal colour importance | `src/metametro/bench/catalog.py`, `src/metametro/bench/cgt_loader.py`, `src/metametro/bench/scoring/feature_importance/universal/colour_importance.py`, `tests/test_bench.py`, `tests/test_feature_importance.py` | `implemented` | Closed `#197`, `#198`, `#282` |
| 5 | `README.md` / `CONTRIBUTING.md` | CLI entry point `metametro` (`benchbuild`, `colour`, `convert`, `validate`, `edit`, etc.) and 5 runnable examples | `src/metametro/cli.py`, `examples/*/run.py`, `tests/test_cli.py` | `implemented` | Verified on `feat/mm-30-tasks` |
| 6 | `docs/contracts.md` / `docs/formats.md` | CDBG edit proposals (`duplicate_unitig`, `merge_parallel`, `split_node`, `collapse_bubble`, etc.) | `src/metametro/edits.py`, `tests/test_edits.py` | `implemented` | Closed `#1108` |
| 7 | `README.md` / `tests/test_version.py` | Mandatory test count (`399`) and CI split (`required-tests.yml` vs `full-tests.yml`) | `tests/test_version.py::test_readme_mandatory_count_matches_collection`, `.github/workflows/` | `implemented` | Enforced automatically |
| 8 | `AGENTS.md` / `agents/skills/` / `.cursor/skills/` | Skills mirrored into `.cursor/skills/` including `do-bench` | `agents/skills/do-bench/SKILL.md`, `.cursor/skills/do-bench`, `tests/test_bench.py` | `implemented` | Closed `#258`, `#218` |
| 9 | `docs/manifest.md` | Constitution / architectural decisions | `docs/manifest.md` | `partial` | Duplicate of blocked `#1278` / `#1279` (awaiting owner sign-off) |
| 10 | `docs/contracts.md` | Empty Kraken hitlist policy and edge orientation retention | `src/metametro/contracts/classifiers.py`, `src/metametro/formats/cdbg/model.py` | `partial` | Duplicate of blocked `#1356`/`#1357` and `#1358` (awaiting owner sign-off) |

## Follow-up Actions
- **New gaps:** none beyond already-tracked tasks; assembly-on-assembly implementation tasks (`#307`, `#317`, `#302`, `#204`, `#333`, `#297`, `#205`) are queued in the active sprint.
- **Confirmed duplicates:** `#1278`/`#1279` (manifest), `#1356`/`#1357` (empty Kraken hitlist), `#1358` (edge orientation).
- **Reusable template:** `docs/audits/README-DOCS-AUDIT-TEMPLATE.md` is ready for MetaMalevich, ParaGVAE, and BubbleBlower audits.
