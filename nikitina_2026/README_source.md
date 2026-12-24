# English Olfactory Lexicon for LIWC-22

## Overview

This repository contains an English-language olfactory lexicon developed for use with the **Linguistic Inquiry and Word Count (LIWC-22)** framework. The lexicon is a structured taxonomy of 857 terms related to olfactory experience, covering evaluative descriptors, odour character attributes, and odour source categories. The lexicon is designed to support computational text analysis of smell-related language in personal narratives, reviews, and other natural language corpora.

---

## Repository Contents

| File | Format | Description |
|---|---|---|
| `26_February_Eng_LIWC_Dictionary.dicx` | DICX (CSV) | LIWC-22 compatible dictionary file |
| `26_February_Eng_LIWC_Dictionary.csv` | CSV | Plain-text version of the lexicon |
| `26_February_Eng_LIWC_Dictionary.xlsx` | Excel | Formatted spreadsheet with Legend sheet |
| `README.md` | Markdown | This file |

---

## Taxonomy Structure

Each entry in the lexicon is classified across two main dimensions: **evaluative character** and **odour source**. All binary columns use `1` to indicate membership; empty cells indicate non-membership.

### Evaluative Dimension

| Column | Description |
|---|---|
| `character_eval` | The term functions as an olfactory character evaluation (descriptor) |
| `eval_positive` | The term carries a positive evaluative valence |
| `eval_negative` | The term carries a negative evaluative valence |
| `eval_neutral` | The term carries a neutral or purely descriptive evaluative valence |

> **Methodological note:** Entries with `character_eval=1` and no valence column populated represent terms where evaluative valence is intentionally unassigned due to documented cross-individual or cross-cultural variability in olfactory perception.

### Source Dimension

| Column | Description |
|---|---|
| `source` | The term denotes an odour source (parent category) |
| `source_natural` | Natural source (biological or organic substances) |
| `source_artificial` | Artificial or synthetic source |
| `source_food_taste` | Food or taste-related source |
| `source_drinks` | Beverage-related source |
| `source_flowers/plants/berries/fruits` | Botanical source |
| `source_animal` | Animal-derived source |
| `source_human` | Human body-related source |
| `source_nature` | Natural environment or outdoor source |

> **Note:** A small number of source entries (`ammoniac`, `balm`, `church`, `garbage`, `masculine`, `natural`, `poison`) carry `source=1` without a sub-source classification, reflecting their cross-categorical or ambiguous origin in olfactory discourse.

---

## Lexicon Scope and Design Principles

The lexicon encompasses terms drawn from multiple registers of olfactory language, including:

- **Perfumery and fragrance criticism** — technical descriptors, accords, and ingredient names
- **Everyday olfactory language** — common evaluative terms used in general discourse
- **Botanical and zoological sources** — plants, flowers, fruits, berries, and animal-derived materials
- **Food, drink, and culinary sources** — ingredients and flavour-adjacent olfactory terms
- **Industrial and synthetic sources** — chemical compounds and manufactured materials
- **Environmental and nature sources** — outdoor, atmospheric, and landscape-related odour terms

Terms may carry classifications in both the evaluative and source dimensions simultaneously (e.g., `jasmine` is classified as a source under `source_flowers/plants/berries/fruits`, while `floral` is classified as a character evaluation with positive valence).

Several British and American English spelling variants are retained as separate entries (e.g., `camomile`/`chamomile`, `licorice`/`liquorice`, `moldy`/`mouldy`, `gamy`/`gamey`) to ensure broad corpus coverage.

---

## File Format Notes

### DICX format
The `.dicx` file follows the LIWC-22 dictionary format: a comma-separated file with a header row defining category columns, and one entry per row. Values of `1` indicate category membership; empty fields indicate non-membership. This file can be loaded directly into LIWC-22 as a custom dictionary.

### CSV format
Identical in content to the `.dicx` file; provided for use with Python, R, or other analysis environments.

### Excel format
The `.xlsx` file contains two sheets:
- **Olfactory Lexicon** — the full dataset with colour-coded column groups (blue = evaluation, green = source, grey = source sub-categories) and auto-filter enabled
- **Legend** — column definitions and methodological notes

---

## Citation

If you use this lexicon in your research, please cite this dataset as:

> [Author(s)]. (*Year*). *English Olfactory Lexicon for LIWC-22* [Data set]. Zenodo. https://doi.org/[DOI]

---

## Licence

Please refer to the licence file included in this repository for terms of use.

---

## Contact

For questions, corrections, or collaboration enquiries, please use the Zenodo comments section or contact the corresponding author directly.
