# comte_2026 (link-only)

Comte A, Wei Z, Li H, Xing W-Z, Moracci R, Zhang J, Fiorucci S, Jacquin-Joly E (2026).
*Odorant receptor structures predict the major female sex pheromone component in a moth.*
BMC Biology 24:193. doi:10.1186/s12915-026-02717-1 (article CC BY 4.0).

The data are single-sensillum recordings from *Spodoptera picta* pheromone receptors SpicOR5 and
SpicOR75, each expressed in *Drosophila* at1 neurons. There is a screen of 26 moth pheromone compounds
at 10 µg, plus dose-responses from 1 ng to 100 µg. Each stimulus was recorded from 8 flies. The data
sit in https://github.com/chemosim-lab/Data_Phero_SpicOR5-75, a repository with **no license**, so
this archive commits only code and metadata (STANDARDS §12.2).

## Build the tables

```
python build_cids_cache.py      # optional: already done; needs rdkit and PubChem bulk files
python main.py [OUT_DIR]        # downloads the pinned xlsx (sha256-checked) and writes the tables
```

`main.py` writes the tables to `~/pyrfume_downloads/comte_2026/build/` by default. It needs
pandas and openpyxl, and network access for the single GitHub download.

| Table | Rows |
|---|---|
| molecules.csv | 28 |
| stimuli.csv | 64 (one row per compound and dose, plus the blank and hexane controls; blank has no CID) |
| subjects.csv | 2 (SpicOR5, SpicOR75) |
| physiology_1.csv | 896 (per fly: 112 stimulus × receptor × experiment combinations × 8 flies) |
| physiology_2.csv | 112 (summary: recomputed mean and SEM, next to the values the source reports) |

## QC (2026-12-23)

The local build passes `tools/validate_archive.py` with 0 errors and 0 warnings, using a
temporary non-link manifest. Two runs, each starting with a fresh download, give byte-identical
outputs.

Values quoted in the paper match the tables:
- SpicOR5 response to (Z,E)-9,11-14:OAc. Paper: 49 ± 8.3 spikes/s. Archive: 49.0 ± 8.34.
- SpicOR75 response to (E,E)-9,12-14:OAc. Paper: 43 ± 8.0. Archive: 42.75 ± 7.98.
- SpicOR75 response to (Z,Z)-9,11-14:OAc. Paper: 50 ± 8.7. Archive: 50.25 ± 8.68.

The paper calls these values medians, but they equal the means.

All 28 CIDs were checked: the InChIKey of the PubChem structure equals the InChIKey derived from
the source abbreviation.

Problems in the source file, kept as they are and flagged in the tables (details in `manifest.toml` extra):
- In the OR5 dose-response sheet, the mean and SEM cover 7 of the 8 flies.
- 6 per-fly cells in the summary block have the opposite sign from the matching recording blocks.
