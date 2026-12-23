# Contributing to pyrfume-data

All new and revised archives follow [STANDARDS.md](STANDARDS.md). In short:

1. Check `registry/datasets.csv` so nobody else is already working on the dataset; add or update its row.
2. Copy `tools/ingest_template/` to `<surname_year>/`, fill `manifest.toml`, write `main.py`.
3. Run `python <archive>/main.py`, then `python tools/validate_archive.py --counts <archive>` until it reports zero errors.
4. Do the QC checks in STANDARDS.md §13.
5. Open one PR per archive from branch `dataset/<archive>`, using the PR template.

Only openly licensed data (STANDARDS.md §12) can be committed.
