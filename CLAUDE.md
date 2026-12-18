## Agent skills

### Issue tracker

Issues are tracked as GitHub issues in dimadatascience/NanoGen, using the `gh` CLI. See `docs/agents/issue-tracker.md`.

### Triage labels

The five default triage labels (needs-triage, needs-info, ready-for-agent, ready-for-human, wontfix). See `docs/agents/triage-labels.md`.

### Domain docs

Single-context: `CONTEXT.md` and `docs/adr/` at the repo root. See `docs/agents/domain.md`.

`main` holds the canonical `CONTEXT.md`, `docs/adr/` and `docs/versions.md`. On a `genotype-v*` branch, whose copies are stale or absent, read them from main: `git show origin/main:<path>`.

### Tests

Running pytest and nf-test locally, as CI does: see `docs/agents/testing.md`.
