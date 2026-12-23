# LocusLens — agent rules

Read by Google Antigravity (`AGENTS.md` at repo root) and usable by other
coding agents. Keep project-wide conventions here so every tool sees the same
rules.

## Scientific integrity

- **Never fabricate a model prediction, score, or statistic.** If an API call
  returns nothing, write the empty state and say so. A panel showing invented
  numbers is worse than a panel showing none.
- When a value is absent, the UI shows the absence. Do not fall back to a
  plausible-looking default.
- AlphaGenome output is for **non-commercial research only**
  (https://alphagenome.google/terms). Never present a score as a clinical
  diagnosis, medical advice, or risk assessment.

## Secrets

- `ALPHAGENOME_API_KEY` is read from `~/.env`, outside the repo.
- Never commit a key, never print one in logs, and never put one in frontend
  code or any file under `frontend/`. The key must not reach a visitor's
  browser.
- The deployed GitHub Pages site is static: it reads precomputed JSON from
  `frontend/public/data/`. Live API calls happen only in the local FastAPI
  backend or in `scripts/curate_alphagenome.py`.

## Working against third-party SDKs

- Before parsing an SDK response, **confirm its real shape** from the
  installed package source or its type hints. Do not infer structure from
  the shape of the surrounding code.
- `getattr(obj, "field", None)` on a response you have not verified hides
  failures. Prefer explicit access that raises, or a parser that reports when
  it found nothing.
- Condition strings in the locus fixtures must name a condition the model
  actually supports. Check with
  `scripts/curate_alphagenome.py --list-conditions --match <biosample>` before
  inventing one. A composite CURIE such as `UBERON:0000178_CL:0000558` parses
  client-side and is rejected by the server, so a local test proves nothing.
  Cell lines are single `EFO:` terms (K562 is `EFO:0002067`), not a tissue
  term paired with a cell-type term.
- Atlas specifics: `AtlasClient.query_variant` returns
  `Mapping[str, anndata.AnnData]` keyed by scorer name — raw scores in `.X`,
  calibrated scores in the `quantiles` layer, feature names in the `.var`
  `name` column. `.var.index` is a default integer index, not a name.
  `variant_scorers.tidy_scores` may return `None`.

## Code layout

- Parsing logic that both the backend and `scripts/` need lives in
  `backend/app/services/` and is imported by the script via `sys.path`.
  Do not duplicate it.
- Keep network calls out of parsing functions so they stay unit-testable
  without an API key.

## Checks before any commit

```bash
cd backend && python -m ruff check app tests && python -m pytest -q
cd ../frontend && npm run build
```

## Coordination between agents

- One agent per branch. Do not edit the same file from two tools at once.
- Branch names: `fix/…`, `feat/…`, `docs/…`.
