# OdorNet v1.0.0 Data Archive

OdorNet is a standardized molecular olfactory label dataset built with the SEA taxonomy framework: Statistical co-occurrence, Expert correction, and AI-assisted semantic alignment.

This Zenodo archive contains the data files required to inspect and reuse OdorNet v1.0.0. It is a data archive only; executable notebooks, training utilities, and source code are maintained in the GitHub repository.

## Archive Identifiers

- DOI: `10.5281/zenodo.19838456`
- Zenodo record: `https://zenodo.org/records/19838456`
- Zenodo community: `https://zenodo.org/communities/nku-logic/`
- GitHub repository: `https://github.com/NKU-DOIE/OdorNet`

## Contents

| Path | Description |
| --- | --- |
| `data/processed/full_dataset.csv` | Full molecule-level table with `SMILES`, JSON-encoded `Source` provenance records, and 12 primary olfactory labels. |
| `data/processed/dataset_train_aligned.csv` | Fixed training split with unresolved labels preserved as blank cells. |
| `data/processed/dataset_test_aligned.csv` | Fixed validation/evaluation split with explicit `0`/`1` labels only. |
| `data/provenance/source_records.jsonl` | Row-wise source-level provenance records, one JSON object per line. |
| `data/provenance/source_records.csv` | Row-wise source-level provenance records in CSV format. |
| `data/metadata/olfactory_classification_strong_weak.json` | AI-assisted strong/weak descriptor-to-category mapping. |
| `data/metadata/final_specialist_label_mapping.json` | Expert-corrected descriptor-to-category mapping. |
| `data/metadata/olfactory_data_translated.json` | Supporting olfactory descriptor descriptions. |
| `data/raw/merged_8892_cleaned_251230.pkl` | Raw source-level molecule table used to generate provenance and aligned labels. |
| `data_dictionary.md` | Field definitions and label-count summaries. |
| `release_notes.md` | Release notes for this archive. |
| `checksums_sha256.txt` | SHA-256 checksums for archive contents. |

## Dataset Summary

- Molecules in `full_dataset.csv`: 8,892 unique SMILES.
- Source-level provenance records: 23,247 records.
- Primary olfactory label columns: 12.
- Fixed split: 7,114 training molecules and 1,778 validation/evaluation molecules.

## Label Encoding

Processed label columns use:

- `1` or `1.0`: category present.
- `0` or `0.0`: category absent.
- blank cell: unresolved label status.

The aligned files do not include separate Drop, Union, or Intersection versions. These modeling targets should be derived after loading:

- Drop: ignore blank labels during loss and metric computation.
- Union: treat blank labels as positive targets.
- Intersection: treat blank labels as negative targets.

## Source Provenance

In `full_dataset.csv`, `Source` is stored as a JSON-encoded list of source records. When loading this CSV directly with pandas, parse it with:

```python
import json
import pandas as pd

df = pd.read_csv("data/processed/full_dataset.csv")
df["Source"] = df["Source"].apply(json.loads)
```

For row-wise provenance inspection, use `data/provenance/source_records.jsonl` or `data/provenance/source_records.csv`.

## License

Data and metadata in this archive are released under Creative Commons Attribution 4.0 International (CC BY 4.0). Code in the GitHub repository is released separately under the MIT License.
