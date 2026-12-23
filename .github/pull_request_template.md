<!-- Dataset PR template. For infrastructure PRs, delete the sections that do not apply. -->
## Archive
`<surname_year>` — <one-line description>

## Source
- Citation: <authors, year, title, journal>
- DOI / URL: <doi>
- Data location: <Zenodo / Figshare / SI URL>
- Accessed: <YYYY-MM-DD>

## License
- License: <SPDX id or exact text> (`license_class = open | oa_supplement`)
- Evidence: <URL where the license is stated> — quote: "<exact license sentence>"

## Files
| File | Section | Description | Rows |
|---|---|---|---|
| | raw / processed / code | | |

Remote raw files (url + sha256 + size): <list or "none">

## Counts
```
<output of: python tools/validate_archive.py --counts <archive>>
```
Paper vs archive: stimuli <n vs n>, subjects <n vs n>, observations <n vs n>. Discrepancies: <explain>

## QC (STANDARDS.md §13)
- [ ] Validator: 0 errors (warnings explained below)
- [ ] `main.py` re-run from clean checkout → byte-identical outputs
- [ ] Counts reconciled with the paper
- [ ] ≥5 random rows per processed table spot-checked against raw
- [ ] ≥10 CIDs spot-checked by name/structure
- [ ] Value ranges and units checked against the stated scale
- [ ] Unresolved stimuli listed with reasons: <n>
- [ ] `registry/datasets.csv` row updated, `CHANGELOG.md` line added

Warnings explained: <...>

## Reviewer checklist
- [ ] License permits redistribution; evidence link opens and matches
- [ ] Manifest complete; tags from controlled vocabulary
- [ ] No hand-edited processed files; every correction is in code with a reason
- [ ] Column names carry units; missing values are blank
- [ ] One archive only; no unrelated changes
