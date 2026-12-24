# castro_2026 (link-only)

Castro JB, Burton SD, Hallkaj J, Wachowiak M (2026). *Odor representations are structured by
heterogeneous tuning and concentration-dependence of functionally distinct olfactory sensory
neuron subpopulations.* bioRxiv. doi:[10.64898/2026.10.27.762248](https://doi.org/10.64898/2026.10.27.762248)

OSN-terminal GCaMP imaging of the dorsal olfactory bulb (anesthetized mice): 376 glomeruli from
4 mice, 59 odorants, each at a 'low' and a 'high' (25x 'low') concentration. Companion to
`burton_2022` (same lab and odor codes; 185 odorants at a single concentration).

**Why link-only:** the source repository
[WachowiakLab/OdorMapping2-Concentrations](https://github.com/WachowiakLab/OdorMapping2-Concentrations)
has no license (see `terms` in `manifest.toml`), so no data are committed here (STANDARDS.md §12.2).

## Build the tables locally

```bash
python main.py                      # -> ~/.cache/pyrfume-data/castro_2026/ (or $PYRFUME_BUILD_DIR/castro_2026)
python main.py --out /some/dir      # -> /some/dir
```

`main.py` downloads the two source matrices pinned to commit `27ae9aa` (about 160 kB), checks
size and sha256 against `manifest.toml`, and writes:

| File | Content | Rows |
|---|---|---|
| `stimuli.csv` | `Stimulus` = `<odor code>_<low\|high>`; `CID`, `name`, `source_id`, `concentration_regime`, `concentration_rel_low_fold`, `raw_column` | 118 |
| `molecules.csv` | PubChem molecules (from `cids_cache.json`, offline) | 56 |
| `subjects.csv` | `Subject` = `m<mouse>_g<glomerulus index>`; `mouse`, `glomerulus_index`, `x_pos_um`, `y_pos_um` | 376 |
| `physiology_1.csv` | long form `Stimulus`, `Subject`, `response_dF_F` | 44,368 |

Unresolved odorants (CID blank): P3 `2-methoxy-3(5 or 6)-isopropylpyrazine`, S13
`ethyl-2,5-dihydro-4-methylthiazole`, P19 `2-acetyl-3,(5 or 6)-dimethylpyrazine` (reasons in
`manifest.toml` `extra` and `main.py` `REJECT`).

## Converting to a committed open archive

If the authors add a license to the source repository (e.g. a CC-BY-4.0 `LICENSE` file), this
archive becomes a normal committed archive with no code change:

1. In `manifest.toml` `[source]`: set `license = "CC-BY-4.0"`, `license_class = "open"`,
   `license_url` = the new LICENSE file's URL (pinned to its commit), and delete `terms` and the
   "LINK-ONLY archive" sentence of `extra`. Rename the `[outputs]` table to `[processed]`. (If the data files
   changed in that commit, update the `[raw]` URLs, `sha256` and `size_bytes`; otherwise only the
   pinned commit in the URLs may be bumped.)
2. Run `python main.py --in-place` (writes `raw/*.csv` and the four tables into this directory),
   then `python tools/validate_archive.py castro_2026` and commit the new files.

`--in-place` refuses to run while `license_class = "link_only"`, so the data cannot be written
into the repository by accident.
