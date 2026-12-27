# Independent README, Docs & Wiki vs Code Audit Template

Reusable template for independent verification of repository documentation against code across CAMI stages (MetaMetro, MetaMalevich, ParaGVAE, BubbleBlower).

## Scope & Metadata
- **Repository:** `<org>/<repo>`
- **Branch / Commit audited:** `<branch>` (`<short_sha>`)
- **Wiki commit audited:** `<wiki_branch>` (`<wiki_sha>`)
- **Previous audit baseline:** `<path_or_date>`
- **Test command & result:** `<pytest command>` → `<passed / skipped / failed>`

## Claim Verification Table

| # | Document & Section | Claimed Feature / CLI / Contract / Metric | Code / Test Evidence | Verdict (`implemented` / `partial` / `missing`) | Delta vs Previous Audit / Tracker Task |
| --- | --- | --- | --- | --- | --- |
| 1 | `README.md` | ... | `src/...`, `tests/...` | `implemented` | ... |

## Follow-up Actions
- **New gaps (create tracker tasks):** list only verified discrepancies not covered by existing tasks.
- **Confirmed duplicates (annotate existing tasks):** link to open task IDs.
- **Closed since previous audit:** list resolved findings with commit SHAs.
