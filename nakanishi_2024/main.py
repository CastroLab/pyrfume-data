#!/usr/bin/env python
"""Processing workflow for nakanishi_2024 (MultiScent-20 digital odour identification test).

Regenerates every [processed] file in manifest.toml from the [raw] SPSS file.
Deterministic; no network access (no stimulus is a single molecule, so no PubChem lookup).

Raw: binary_data_irt_analysis.sav (Zenodo 10.5281/zenodo.8079860, CC-BY-4.0).
  1852 rows (one per participant, no ID column, no demographics) x 20 columns, one per odour
  item; 1 = correct answer chosen in the 4-AFC task, 0 = incorrect. The file holds the binary
  scores only: the distractor that was chosen is not released.

Extra dependency: pandas.read_spss needs `pyreadstat` (the only reader for SPSS .sav files).
"""
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
RAW = HERE / "binary_data_irt_analysis.sav"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

# Item column names in the .sav file, in file order. Asserted so a changed file fails loudly.
ITEMS = [
    "Smoke", "Lavender", "Coconut", "Mint", "Vanilla", "Tire", "Rose", "Coffee", "Grass",
    "Bubblegum", "Menthol", "Grape", "Clove", "Strawberry", "Banana", "Orange", "Cinnamon",
    "Garlic", "Pizza", "Onion",
]


def main():
    raw = pd.read_spss(RAW, convert_categoricals=False)
    assert list(raw.columns) == ITEMS, list(raw.columns)
    assert raw.shape == (1852, 20), raw.shape
    assert raw.notna().all().all()
    assert set(pd.unique(raw.values.ravel())) <= {0.0, 1.0}

    # Subjects: the file has no participant ID; we number rows 1..N in file order.
    # No demographics are released in the deposit, so subjects.csv holds the ID only.
    raw.index = pd.RangeIndex(1, len(raw) + 1, name="Subject")
    subjects = pd.DataFrame(index=raw.index)
    subjects["source_row"] = raw.index - 1  # 0-based row position in the .sav file

    # Stimuli: the 20 odour items. Stimulus ID = item label as in the source (lowercased).
    # The odours are proprietary oil-based preparations made by Givaudan (paper, Methods); the
    # source names the target descriptor, not a molecule, so no CID is assigned (STANDARDS §6).
    # "Menthol" is an answer label for a commercial odour capsule, not a stated pure compound.
    stimuli = pd.DataFrame(
        {
            "Stimulus": [i.lower() for i in ITEMS],
            "name": ITEMS,
            "item_column": list(range(1, len(ITEMS) + 1)),  # column order in the .sav file
            "preparation": "oil-based odour solution (35 uL) in polymer capsule, Givaudan",
        }
    ).set_index("Stimulus")

    # Behavior: long form, one row per participant x item.
    long = raw.rename(columns=str.lower).reset_index().melt(
        id_vars="Subject", var_name="Stimulus", value_name="correct"
    )
    long["correct"] = long["correct"].astype(int).astype(bool)
    order = {s: k for k, s in enumerate(stimuli.index)}
    long["_o"] = long["Stimulus"].map(order)
    behavior = (
        long.sort_values(["_o", "Subject"], kind="mergesort")
        .drop(columns="_o")
        .set_index("Stimulus")[["Subject", "correct"]]
    )

    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)
    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    behavior.to_csv(HERE / "behavior_1.csv", **CSV_KW)


if __name__ == "__main__":
    main()
