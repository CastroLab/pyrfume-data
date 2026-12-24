# OdorNet Data Dictionary

This data dictionary describes the processed OdorNet files currently present in the repository:

- `data/processed/full_dataset.csv`
- `data/processed/dataset_train_aligned.csv`
- `data/processed/dataset_test_aligned.csv`
- `data/provenance/source_records.jsonl`
- `data/provenance/source_records.csv`

Field definitions are based only on the files present in this repository.

## Table-Level Summary

| File | Rows | Columns | Duplicate SMILES | Notes |
| --- | ---: | ---: | ---: | --- |
| `data/processed/full_dataset.csv` | 8,892 | 14 | 0 | Full aligned molecule-level table with `Source`. |
| `data/processed/dataset_train_aligned.csv` | 7,114 | 13 | 0 | Training split; contains blank label cells. |
| `data/processed/dataset_test_aligned.csv` | 1,778 | 13 | 0 | Held-out test split; no blank label cells observed. |
| `data/provenance/source_records.jsonl` | 23,247 | 7 | Not applicable | Row-wise source-level provenance records in JSON Lines format. |
| `data/provenance/source_records.csv` | 23,247 | 7 | Not applicable | Row-wise source-level provenance records in CSV format. |

The train and test SMILES sets are disjoint, and their union equals `data/processed/full_dataset.csv`.

## General Label Encoding

| Value | Meaning |
| --- | --- |
| `1` or `1.0` | The molecule is annotated with the odor category. |
| `0` or `0.0` | The molecule is not annotated with the odor category. |
| Blank cell | Missing, unresolved, or policy-dependent label status. To be confirmed at the source-curation level. |

The `data/processed/full_dataset.csv` file stores numeric labels as `0.0`/`1.0`, while the train/test split files store labels as `0`/`1`. These encodings should be treated equivalently after numeric parsing.

## Columns

| Column | Type | Files | Description |
| --- | --- | --- | --- |
| `SMILES` | string | all processed CSVs | Molecular structure represented as a SMILES string. No duplicate SMILES were observed. |
| `Source` | JSON string in CSV; parsed list of dictionaries when loaded with `load_odornet()` | `full_dataset.csv` only | JSON-encoded list of source-level records. Observed keys include `Source`, `Original_SMILES`, `Original_Labels`, `Pre_Processed_Labels`, `Original_IUPACname`, and `Processed_Labels`. |
| `animalic&ambery` | binary / blank | all processed CSVs | Primary olfactory category label for animalic and ambery odors. Exact descriptor membership: To be confirmed. |
| `sweety&gourmand` | binary / blank | all processed CSVs | Primary olfactory category label for sweet and gourmand odors. Exact descriptor membership: To be confirmed. |
| `floral` | binary / blank | all processed CSVs | Primary olfactory category label for floral odors. |
| `fruity&vegetable` | binary / blank | all processed CSVs | Primary olfactory category label for fruity and vegetable-like odors. Exact descriptor membership: To be confirmed. |
| `pungent&disagreetable` | binary / blank | all processed CSVs | Primary olfactory category label for pungent and disagreeable odors. The column name is kept exactly as released in the CSV files. |
| `green&herbal` | binary / blank | all processed CSVs | Primary olfactory category label for green and herbal odors. |
| `nutty` | binary / blank | all processed CSVs | Primary olfactory category label for nutty odors. |
| `woody&mossy` | binary / blank | all processed CSVs | Primary olfactory category label for woody and mossy odors. |
| `resinous&balsamic` | binary / blank | all processed CSVs | Primary olfactory category label for resinous and balsamic odors. |
| `cooked` | binary / blank | all processed CSVs | Primary olfactory category label for cooked odors. Exact descriptor membership: To be confirmed. |
| `odorless` | binary / blank | all processed CSVs | Label indicating odorless molecules. |
| `spice` | binary / blank | all processed CSVs | Primary olfactory category label for spice odors. |

## Source Metadata

`Source` is serialized as a JSON array in `data/processed/full_dataset.csv`. Each element corresponds to one source-level annotation record for the molecule. The repository loader parses this column with `json.loads`; direct pandas loading requires the same explicit parsing step.

The same records are also provided in row-wise provenance tables:

- `data/provenance/source_records.jsonl`: one JSON object per source-level record.
- `data/provenance/source_records.csv`: one CSV row per source-level record.

The currently observed source record fields are:

| Field | Description |
| --- | --- |
| `SMILES` | Canonical molecule SMILES used as the molecule-level join key. Present in row-wise provenance files. |
| `Source` | Source identifier, for example a literature or open-database source name. |
| `Original_SMILES` | SMILES string as found in the original source record. |
| `Original_Labels` | Raw labels as stored in the source record. |
| `Pre_Processed_Labels` | Intermediate normalized labels before final processing. |
| `Original_IUPACname` | Source-level IUPAC name when available. |
| `Processed_Labels` | Processed odor descriptors used by the SEA mapping workflow. |

## Fields Not Present

The current processed CSV files do not include the following fields:

- `CAS`
- `molecule_id`
- `raw_label` as a top-level column
- `standardized_label` as a top-level column
- `primary_category` as a single categorical column
- `secondary_category`
- `split`
- explicit `Union`, `Intersection`, or `Drop` columns

If these fields are part of the full manuscript dataset, they should be released as additional tables or documented as unavailable in this repository.

## Positive Label Counts

Positive counts in `data/processed/full_dataset.csv`:

| Label | Positive count |
| --- | ---: |
| `green&herbal` | 2,809 |
| `fruity&vegetable` | 1,711 |
| `floral` | 1,619 |
| `odorless` | 1,359 |
| `pungent&disagreetable` | 1,306 |
| `sweety&gourmand` | 1,300 |
| `woody&mossy` | 1,091 |
| `spice` | 662 |
| `resinous&balsamic` | 515 |
| `animalic&ambery` | 442 |
| `nutty` | 327 |
| `cooked` | 301 |

## Missing Label Counts

Missing counts in `data/processed/full_dataset.csv`:

| Label | Blank cells |
| --- | ---: |
| `fruity&vegetable` | 2,635 |
| `sweety&gourmand` | 1,945 |
| `pungent&disagreetable` | 1,786 |
| `animalic&ambery` | 1,550 |
| `green&herbal` | 1,544 |
| `woody&mossy` | 1,490 |
| `spice` | 1,328 |
| `cooked` | 1,101 |
| `floral` | 1,066 |
| `nutty` | 590 |
| `resinous&balsamic` | 542 |
| `odorless` | 228 |
