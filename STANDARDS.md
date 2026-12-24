# Pyrfume-Data Archive Standards (v1.1)

This document is the binding specification for every new or revised archive in pyrfume-data.
Words in **MUST / SHOULD / MAY** have their RFC 2119 meanings. `tools/validate_archive.py`
checks every rule marked **[V]**; the rest are checked by the human/agent reviewer.

Existing archives predate this spec and are not required to conform until they are revised.

---

## 1. Archive naming

- **[V]** Directory name: `surname_year` using the first author's surname, lowercase ASCII,
  diacritics stripped (`Müller` → `muller`), and the year of the primary publication. Regex:
  `^[a-z]+_(19|20)\d{2}[a-z]?$`.
- If an archive with that name already exists, append `a`, `b`, … (`sharma_2021a`).
- Databases with no single paper MAY use a lowercase database name (`^[a-z][a-z0-9]+$`, e.g.
  `aromadb`). Such names need reviewer approval in the PR.
- One archive = one primary source (paper or data release). Do not merge unrelated studies.

## 2. Required files

| File | Required | Purpose |
|---|---|---|
| `manifest.toml` | **MUST** | Metadata, license, file inventory |
| `main.py` | **MUST** | Deterministic workflow: raw → processed |
| `molecules.csv` | **MUST** if any stimulus is a resolvable molecule | PubChem-standard molecule table |
| `stimuli.csv` | **MUST** | Every stimulus used, mapped to CID / mixture / identifier |
| `behavior.csv` or `behavior_N.csv` | **MUST** for psychophysics/behavior data | Measurements |
| `physiology.csv` / `physiology_N.csv` | for receptor, electrophysiology, imaging data | Measurements |
| `subjects.csv` | **MUST** if measurements are per subject (person, animal, receptor, cell, sensor) | Subject metadata |
| `mixtures.csv` | **MUST** if any stimulus is a mixture | Mixture composition (long form) |
| `LICENSE` | **MUST** unless the license is a standard SPDX license named in the manifest | License text / terms |
| `cids_cache.json` | **MUST** if `main.py` queries PubChem | Frozen identifier → CID lookups |
| raw files | **SHOULD** be committed when ≤ 50 MB and license allows | Exact files as downloaded |

`behavior*` / `physiology*` file names MAY carry a short descriptive suffix after the number
only if the manifest documents it (prefer `behavior_1.csv`, `behavior_2.csv`).

## 3. manifest.toml

Backward-compatible with the existing sections `[source]`, `[raw]`, `[processed]`, `[code]`.

```toml
# Manifest for Surname et al., 2020: short description
[source]
doi = "10.1038/s41586-020-0000-0"          # bare DOI, no https://doi.org/ prefix. Use url if no DOI.
url = "https://zenodo.org/records/123456"    # landing page of the data (SHOULD)
title = "Exact title of the paper or data release"
authors = "AB Surname, CD Other"             # existing pyrfume style: initials then surname
year = 2020                                  # integer  [V required]
tags = "human;intensity;pleasantness;academic"  # ';'-separated, controlled vocabulary  [V]
license = "CC-BY-4.0"                        # SPDX id when one exists, else exact short text  [V required]
license_url = "https://creativecommons.org/licenses/by/4.0/"  # where the license was verified  [V required]
license_class = "open"                       # open | oa_supplement | nc | link_only  [V required]
accessed = 2026-12-23                        # ISO date the raw data were downloaded  [V required]
extra = "Free text: caveats, deviations from the paper, unresolved stimuli"

[raw]
"tableS1.xlsx" = "Supplementary Table 1: ratings per subject"                       # committed file
"recordings.nwb" = { description = "Raw NWB file", url = "https://dandiarchive.org/...", sha256 = "<64 hex>", size_bytes = 123456789 }  # remote file

[processed]
"molecules.csv" = "Molecules used (PubChem)"
"stimuli.csv" = "Maps stimulus to CID, concentration and solvent"
"behavior_1.csv" = "Intensity ratings, long form: Stimulus, Subject, Rep, intensity_0_100"

[code]
"main.py" = "Processing workflow"

[qc]                                         # optional; written by the author from validator output
validator_version = "1.0"
n_stimuli = 480
n_molecules = 476
n_rows = 123456
unresolved_stimuli = 4
notes = "4 stimuli are essential oils without CID"
```

Rules:
- **[V]** `[source]` MUST contain `title`, `authors`, `year`, `tags`, `license`, `license_url`,
  `license_class`, `accessed`, and one of `doi` / `url`.
- **[V]** Every file in the archive directory except `manifest.toml` MUST be listed in exactly one
  of `[raw]`, `[processed]`, `[code]` (or be `LICENSE`, `README.md`, `cids_cache.json`, `qc_report.json`).
- **[V]** Every file listed and not remote MUST exist.
- **[V]** A remote `[raw]` entry is an inline table with `url` (https), `sha256` (64 lowercase hex)
  and `size_bytes` (int). Remote files MUST be hosted at a durable archive (Zenodo, Figshare,
  Dryad, OSF, DANDI, GEO/SRA, institutional repository, journal SI). Dropbox / Google Drive links
  are forbidden for new archives.

## 4. Controlled tag vocabulary  [V]

| Class | Tags |
|---|---|
| organism | `human`, `rodent`, `mouse`, `rat`, `drosophila`, `mosquito`, `insect`, `harpegnathos`, `moth`, `honeybee`, `zebrafish`, `fish`, `celegans`, `dog`, `primate`, `invitro`, `nonbiological` |
| data | `odorCharacter`, `intensity`, `pleasantness`, `familiarity`, `threshold`, `similarity`, `discrimination`, `identification`, `receptorResponse`, `electrophysiology`, `imaging`, `olfactoryBulb`, `piriform`, `antennalLobe`, `behavior`, `transcriptomics`, `chemosensor`, `gcOlfactometry`, `physicochemical` |
| stimuli | `mixtures`, `naturalProducts`, `enantiomers` |
| source | `academic`, `database`, `industry`, `crawled` |

Every archive MUST have at least one organism tag (use `nonbiological` for e-nose / pure chemistry),
at least one data tag, and exactly one source tag. New tags require an edit to this table and to
`tools/validate_archive.py` in a separate PR. `rodent` is retained for legacy archives; new archives
use `mouse` / `rat` (both MAY be combined with `rodent`).

## 5. molecules.csv  [V]

- Columns, exactly and in order: `CID,MolecularWeight,IsomericSMILES,IUPACName,name`
  (the output of `pyrfume.from_cids`).
- `CID` is a positive integer PubChem Compound ID, unique, rows sorted ascending.
- `MolecularWeight`, `IsomericSMILES` MUST be non-blank. `IUPACName` MAY be blank only when PubChem
  has none. `name` is the common name (PubChem synonym or the name used in the paper).
- Only molecules actually used as stimuli (or mixture components) appear. No unused CIDs.
- CIDs MUST come from PubChem lookups of identifiers given in the source (CAS, name, SMILES,
  InChIKey), with the lookup frozen in `cids_cache.json`. Prefer CAS or SMILES over names.
  Stereo-specific stimuli MUST map to the stereo-specific CID when the source specifies it.
- Lookups MAY use the PubChem REST API (`pyrfume.from_cids` and friends) or the offline resolver
  `tools/pubchem_bulk.py`, which reads PubChem's FTP bulk files and gives the same columns. When the
  bulk resolver is used, `cids_cache.json` MUST record `"resolver": "pubchem_bulk"` and the bulk-file
  download date, and `main.py` builds `molecules.csv` from the cache alone (no network).
- `cids_cache.json` layout: `{"resolver": ..., "pubchem_snapshot": "YYYY-MM-DD", "lookups":
  {"<identifier as given in source>": {"cid": int|null, "via": "cas|name|smiles|inchikey|source_cid",
  "candidates": [...]}}, "properties": {"<cid>": {CID, MolecularWeight, IsomericSMILES, IUPACName, name}}}`.
  Ambiguous lookups (more than one candidate) are resolved only by a second identifier from the
  source (e.g. CAS confirms name), never by choosing one; otherwise `cid` is null.
- **Never invent, guess or hand-pick a CID.** If a lookup is ambiguous or fails, the stimulus is
  unresolved (§6).

## 6. stimuli.csv  [V]

- First column `Stimulus`, unique, no blanks. Stimulus IDs are the source's own IDs when they exist,
  else sequential integers or the CID for one-molecule-per-stimulus datasets.
- Single-molecule stimuli: a `CID` column (nullable integer). Every non-blank CID MUST be in
  `molecules.csv`.
- Unresolved stimuli (essential oils, natural extracts, proprietary materials, failed lookups):
  `CID` blank, plus the original identifier in `name` and/or `CAS` columns. Counted in `[qc]`.
- Mixtures: a `Mixture` column referencing `mixtures.csv` (CID blank for that row).
- Concentration and solvent SHOULD be columns here when they vary by stimulus:
  `concentration_<unit>` (e.g. `concentration_pct_v_v`, `concentration_M`, `dilution_fold`) and
  `solvent` (lowercase, e.g. `mineral oil`, `propylene glycol`, `water`, `dipropylene glycol`).
- Recommended extra columns: `name`, `CAS`, `source_id`.

## 7. mixtures.csv  [V]

Long form, one row per component:

`Mixture,CID,concentration_<unit>,solvent` (plus `name` for components without CID).

`Mixture` values are referenced by `stimuli.csv`. Legacy archives that encode mixtures as
comma-separated CID strings remain valid but new archives MUST use this form.

## 8. Measurement tables (behavior*, physiology*)  [V for references]

- First column is an ID column that references stimuli: `Stimulus`, or for pairwise data
  `StimulusA`, `StimulusB`. Values MUST exist in `stimuli.csv`.
- If a `Subject` column is present, values MUST exist in `subjects.csv`.
- Prefer **long/tidy** form: one row per observation (stimulus × subject × replicate × descriptor).
  Wide form (e.g. descriptor columns) is allowed when the source is natively wide and the manifest
  says so.
- Units and scales in column names: `intensity_0_100`, `pleasantness_neg5_pos5`,
  `threshold_log10_M`, `ec50_log10_M`, `response_dF_F`, `firing_rate_Hz`. Booleans as `True/False`.
- Missing values are empty cells. Never encode missing as 0, -1, 999, `NA` strings inside numeric
  columns.
- No exact duplicate rows (**[V]** warning) unless replicate structure is documented.
- No fully empty columns (**[V]**).
- Text values: UTF-8, trimmed, lowercase controlled descriptors where the source uses a fixed
  descriptor list; original spelling kept in a `raw_*` column if normalised.
- Receptor data: subject = receptor; `subjects.csv` carries `gene_symbol`, `species`,
  `accession` (RefSeq/UniProt/GenBank), `variant`.
- Neural data: subject = animal/cell/ROI; derived tidy tables (trial-averaged responses,
  per-trial responses) are committed; raw NWB/MAT stays remote (§3).

## 9. subjects.csv  [V]

First column `Subject`, unique. Demographics only as released by the source (age bins, sex) —
never add or infer identifying information.

## 10. main.py — the workflow

- MUST regenerate every `[processed]` file from `[raw]` files, deterministically. Running
  `python main.py` twice yields byte-identical outputs.
- Python 3.10+, pandas. Allowed deps: `pandas`, `numpy`, `openpyxl`, `xlrd`, `toml`, `pyrfume`,
  `requests` (PubChem only), `pynwb`/`h5py`/`scipy` (neural data). Other deps need justification.
- Network: the only permitted network access is PubChem identifier lookups, and only when
  `cids_cache.json` does not already contain the identifier. With a complete cache `main.py`
  MUST run offline. Remote raw files are downloaded by `main.py` only if absent, and their sha256
  MUST be verified.
- Write CSVs with `index=True` when the index is the ID column, `float_format` unset (no lossy
  rounding), `lineterminator="\n"`, UTF-8.
- Every manual correction (typo fix, CAS fix, dropped row) is in code with a comment citing why.
  No hand-edited processed files.
- Notebooks MAY accompany `main.py` but MUST NOT be the only workflow.

## 11. Size and storage  [V]

- Each committed file ≤ 50 MB. Archive total committed ≤ 200 MB.
- Larger raw files stay at their durable host, referenced by url+sha256+size (§3). Processed
  tables over 50 MB SHOULD be split by a natural key (e.g. `physiology_1.csv` per experiment).
- No Git LFS for new archives.

## 12. Licensing

Policy (maintainer decision, 2026-12-23): be permissive. Include any data we are allowed to
redistribute, with its terms recorded exactly; link to the rest.

### 12.1 Redistributable data (committed to the repo)
- `license_class = "open"`: an explicit license that allows redistribution and modification, including
  ShareAlike (CC0, CC-BY, CC-BY-SA, ODC-BY, ODbL, PDDL, MIT/BSD/Apache/GPL for code-hosted data,
  US-government public domain). ShareAlike/GPL archives say so in `extra`.
- `license_class = "oa_supplement"`: supplementary data of an article published under CC-BY (or
  more permissive); `license_url` points at the article's license statement.
- `license_class = "nc"`: non-commercial licenses (CC-BY-NC, CC-BY-NC-SA) or a source stating
  "research use only" alongside an otherwise permissive license. Committed like open data; the exact
  terms are quoted in `[source] terms` and the README inventory flags them.
- Where two statements conflict (e.g. a CC-BY page that also says "research only"), use the more
  restrictive class and quote both in `terms`.

### 12.2 Link-only archives (`license_class = "link_only"`)
For data with no license, "all rights reserved", "available on request", no-derivatives (ND), or terms
that forbid redistribution, but with a real olfaction link and a public or gated download:
- Commit ONLY: `manifest.toml`, `main.py` (+ helper `*.py`), optional `README.md`, `LICENSE` (the
  source's terms, if any), `cids_cache.json`. No raw or processed data files. [V]
- `[source] terms` = the exact quoted terms of use, with `license_url` pointing at them. [V]
- `[raw]` entries are inline tables with `url`, `sha256`, `size_bytes` (sha256 may be omitted only for
  gated sources; say so in `extra`). [V]
- `[outputs]` (instead of `[processed]`, which a link-only manifest MUST NOT have) lists every
  table `main.py` builds locally: `"behavior_1.csv" = "description with units"`. Names follow §§4-9. [V]
- `main.py` downloads from the source (or, for login/agreement-gated sources, expects files the user
  obtained themselves at a documented path; never work around a gate) and builds the standard
  tables locally, following §§4-10 exactly as if they were committed.
- Link-only archives are counted separately from committed data in progress reports.

### 12.3 Not acceptable
- Data obtained by bypassing a login, paywall, or agreement; personal data whose release terms do not
  cover redistribution. Record these in the ledger as `rejected` with the reason.
- Attribution always: `LICENSE` or manifest `license` + `license_url` (+ `terms`), and the `[source]` citation.

## 13. Quality control

Before opening a PR, the author MUST:
1. Run `python tools/validate_archive.py <archive>` → zero errors. Warnings explained in the PR.
2. Re-run `main.py` from a clean checkout and confirm byte-identical outputs (`git status` clean).
3. Reconcile counts with the paper: number of stimuli, subjects, observations — any mismatch
   explained in `extra` and the PR.
4. Spot-check at least 5 random rows of each processed table against the raw source.
5. Spot-check at least 10 CIDs (or all if fewer) by name/structure against the source.
6. Check value ranges against the stated scale; check for unit errors (e.g. % vs fraction).
7. Report unresolved stimuli and why.

## 14. Pull requests

- One archive per PR. Branch `dataset/<archive>`. Infrastructure changes in `infra/<topic>`.
- PR title: `Add <archive>: <short description>` (or `Update <archive>: …`).
- Body follows `.github/pull_request_template.md`, including validator `--counts` output and the
  QC checklist from §13.
- Dataset PRs MUST NOT edit `registry/datasets.csv` or `CHANGELOG.md` (that caused merge conflicts
  across parallel PRs). The lead maintains both in batched `infra/ledger-*` PRs from each dataset
  PR's body and counts.
- Dataset PRs are based on `main` (after the standards PR merged).
- No unrelated changes. Do not regenerate README inventory in dataset PRs (done in batch).

## 15. Recordkeeping

- `registry/datasets.csv` is the ledger of **every candidate considered**, including rejected ones.
  Columns: `archive,title,doi,license,license_class,organism,data_types,status,pr_url,owner_agent,n_stimuli,n_rows,notes,updated`.
  `status` ∈ `candidate`, `in_progress`, `pr_open`, `merged`, `rejected`, `deferred`. `notes` gives
  the reason for `rejected`/`deferred`. `updated` is an ISO date.
- `CHANGELOG.md`: one line per archive added/changed: `YYYY-MM-DD  add <archive> (<n_rows> rows, <n_molecules> molecules) #PR`.
- Counts for progress tracking come from `python tools/validate_archive.py --counts --all`.
