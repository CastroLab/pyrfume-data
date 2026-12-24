# carey_2010 (link-only)

Carey AF, Wang G, Su CY, Zwiebel LJ, Carlson JR (2010). Odourant reception in the malaria mosquito
*Anopheles gambiae*. *Nature* 464:66-71. doi:10.1038/nature08834 (PMC2833235, NIH author manuscript).

50 functional *An. gambiae* odourant receptors (AgOrs), each expressed in the *Drosophila* ab3A
"empty neuron", recorded by single-unit electrophysiology against 110 odourants (10^-2) and the 3
diluents: 5,650 mean responses (spikes/s, spontaneous rate subtracted) with SEM.

**No data is committed.** The article and its Supplementary Information carry no open license. PMC
gives only the Nature author-manuscript terms:

> Users may view, print, copy, download and text and data- mine the content in such documents, for the
> purposes of academic research, subject always to the full Conditions of use:
> http://www.nature.com/authors/editorial_policies/license.html#terms

Under STANDARDS.md §12.2 this archive holds only the code and the frozen PubChem lookups.

## Build the tables locally

```
sudo apt-get install poppler-utils        # pdftotext, for Supplementary Table 1 (CAS numbers)
python carey_2010/main.py                 # downloads 2 files (6 MB) from the PMC OA bucket, checks sha256
python carey_2010/qc.py                   # optional: writes qc_report.json into the same build directory
```

`main.py` writes `molecules.csv` (111), `stimuli.csv` (113), `mixtures.csv` (2 rows), `subjects.csv` (50)
and `physiology_1.csv` (5,650 rows) to a build directory outside the repository:
`$PYRFUME_BUILD_DIR/carey_2010/` (default `~/.cache/pyrfume-data/carey_2010/`), with the downloaded raw
files in its `raw/` subdirectory. `--out DIR` picks another directory (both scripts take it);
`--in-place` (write into the archive directory) is refused while `manifest.toml` says
`license_class = "link_only"`. A run therefore leaves `git status` clean. See `manifest.toml`
`[outputs]` and `extra` for the columns, corrections and caveats.

## QC summary (qc.py, 20 checks, 0 failed)

- Counts: 110 odourants, 3 diluents, 50 receptors, 5,500 odourant x receptor cells, matching the paper.
- 53 odourants flagged `tested_in_hallem_2006`, matching the paper's "Fifty-three of the 110 odourants".
- Supp. Table 2b symbol bins agree with 2c minus the diluent response in 4,792 of 4,792 non-inhibited cells.
  All 708 "inhibited" cells have a negative diluent-subtracted mean.
- Receptor tuning-curve kurtosis recomputed from the built table matches Supp. Table 3a for all 34 listed
  receptors to within 0.28 (e.g. AgOr5 30.60 printed vs 30.64; AgOr8 19.36 vs 19.36).
- Main text: no acid or amine odourant gives a response of 50 spikes/s or more at any AgOr. Confirmed (0 cells).
- 20 random rows match an independent re-read of the xls. 16 CIDs were spot-checked for stereochemistry.
