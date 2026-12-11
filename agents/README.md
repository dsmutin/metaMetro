# Portable agent pack

Rules and skills for any IDE. Cursor also mirrors rules to `.cursor/rules/`.

Do not depend on a machine-local `~/.cursor` after clone.

- `rules/` — always-on project conventions
- `skills/` — `cfa-viz`, `code-review`, `debug`. Only `cfa-viz` is mirrored to `.cursor/skills/` (a symlink). `code-review` and `debug` are self-contained skills (their report outlines live in `SKILL.md`); the optional `artifact-registry` rule is not in this repository.
