# Bundled reference data

This directory is **generated**, not hand-edited:

```bash
python scripts/fetch_data.py       # cache the UniProt download
python scripts/build_web_db.py     # copy it in here, plus the demo sequences
```

It is empty in a fresh checkout. When empty, `docs/try/` falls back to fetching the
allergen set from the UniProt REST API directly in the visitor's browser, which works
but depends on UniProt being reachable and sending permissive CORS headers.

Committing the generated files makes the site self-contained and pins it to a known
reference set, which is what you want before a demo.
