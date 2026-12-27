# README / Docs / Wiki Audit Template

Use this template for periodic claim-by-claim audits comparing `README.md`, `CONTRIBUTING.md`, `docs/*.md`, CI workflows, packaging metadata, `cite/tools.bib`, and `metaMetro.wiki/*.md` against the live codebase.

## Required Scope Checklist

- [ ] `README.md` (formats, contracts, install/pins, external tools list, examples, CLI commands, mandatory/optional test counts, scoring)
- [ ] `CONTRIBUTING.md` (setup, test tiers, example CI exclusions, `todo.md` policy)
- [ ] `pyproject.toml` and `environment.yml` / `environment-pyg.yml`
- [ ] `.github/workflows/required-tests.yml` and `.github/workflows/full-tests.yml`
- [ ] `docs/formats.md`, `docs/contracts.md`, `docs/implementation.md`, `docs/manifest.md`, `docs/benchmarks.md`
- [ ] `cite/tools.bib`
- [ ] `metaMetro.wiki/*.md` (`Installation.md`, `Formats.md`, `Contracts.md`, `Colouring.md`, `Benchmarks.md`, `Testing.md`, `Examples.md`)
- [ ] Reconciliation against every item in the previous audit report (with verified git commit SHAs for closed items)

## Evidence Verification Rules

1. Every cited file path, symbol name, and line number MUST be verified on disk at the audited commit.
2. Every test count MUST match `pytest -m mandatory --collect-only -q` at the audited commit.
3. Every closed item in the previous-audit reconciliation MUST cite the actual git commit SHA (code or wiki) that closed it.

## Claim-by-Claim Table

| # | Source (file:line) | Claim | Live Code / Disk Evidence | Verdict |
| --- | --- | --- | --- | --- |
| 1 | | | | VERIFIED / PARTIAL / GAP |

## Previous Audit Reconciliation

| Item | Previous Finding | Current Status | Closing Commit / Live Evidence |
| --- | --- | --- | --- |
| 1 | | CLOSED / PARTIAL / OPEN | |

## Summary of Genuine Open Gaps

- List each real gap with exact file:line location and concrete remediation.
