#!/usr/bin/env python
"""Processing workflow for ward_2021 (olfactory crossmodal correspondences, Zenodo 10.5281/zenodo.5512006 / 5601514).

68 participants smelled 10 unlabeled essential oils and rated each for shape angularity, texture and
pleasantness (9-point scales) and chose a matching colour (CIE L*a*b*); 60 of them also matched a pitch
(20 Hz - 20 kHz). Perceptual data from Ward, Wuerger & Marshall 2021, J. Percept. Imaging 4:020402.

Regenerates every [processed] file in manifest.toml from perceptual_data_zenodo5512006.zip
(7 headerless CSVs: rows = participants, columns = the 10 odours in a fixed order). Deterministic, offline.
Stimuli are commercial essential oils / fragrance oils: no molecules, no PubChem lookups.
"""
import io
import zipfile
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
CSV_KW = dict(lineterminator="\n", encoding="utf-8")
RAW_ZIP = HERE / "perceptual_data_zenodo5512006.zip"

# Column order stated in the Zenodo README: "black pepper, caramel, cherry, coffee, freshly cut grass,
# lavender, lemon, orange, peppermint, and pine". Brands from the same README / Heliyon 2022 §2.2.
ODOURS = ["black pepper", "caramel", "cherry", "coffee", "freshly cut grass",
          "lavender", "lemon", "orange", "peppermint", "pine"]
BRAND = {"caramel": "Mystic Moments", "cherry": "Mystic Moments", "coffee": "Mystic Moments",
         "freshly cut grass": "Mystic Moments", "pine": "Mystic Moments",
         "black pepper": "Miaroma", "lavender": "Miaroma", "lemon": "Miaroma",
         "orange": "Miaroma", "peppermint": "Miaroma"}
# raw file -> output column. Scale semantics: see manifest `extra` (texture direction is ambiguous).
MAIN_FILES = {
    "shape.csv": "shape_angularity_1_9",
    "texture.csv": "texture_1_9",
    "pleasentness.csv": "pleasantness_1_9",   # source file name is misspelt; kept
    "L.csv": "colour_L_star",
    "a.csv": "colour_a_star",
    "b.csv": "colour_b_star",
}


def stim_id(name):
    return name.replace(" ", "_")


def read_member(z, name):
    with z.open(f"Perceptual Data/{name}") as fh:
        df = pd.read_csv(io.BytesIO(fh.read()), header=None)
    assert df.shape[1] == len(ODOURS), (name, df.shape)
    df.columns = ODOURS
    return df


def to_long(df, value_col, subject_prefix):
    df = df.copy()
    df.index = [f"{subject_prefix}{i + 1:02d}" for i in range(len(df))]
    long = df.stack().rename(value_col).reset_index()
    long.columns = ["Subject", "odour", value_col]
    long.insert(0, "Stimulus", long.pop("odour").map(stim_id))
    return long


def main():
    with zipfile.ZipFile(RAW_ZIP) as z:
        main_tabs = {col: read_member(z, f) for f, col in MAIN_FILES.items()}
        pitch = read_member(z, "pitch.csv")

    # The six 68-row files are assumed to share the same participant row order (the README describes
    # every file as "sixty-eight different participants (rows)"; L*, a*, b* of one row form one colour).
    n = {len(v) for v in main_tabs.values()}
    assert n == {68}, n
    assert len(pitch) == 60

    # ---- stimuli.csv --------------------------------------------------------------------------
    stimuli = pd.DataFrame({
        "Stimulus": [stim_id(o) for o in ODOURS],
        "name": ODOURS,
        "brand": [BRAND[o] for o in ODOURS],
        "product_type": "essential oil",
        "column_order_in_source": range(1, len(ODOURS) + 1),
    }).set_index("Stimulus").sort_index()

    # ---- behavior_1.csv: one row per odour x participant (68 participants) --------------------
    b1 = None
    for col, df in main_tabs.items():
        long = to_long(df, col, "s")
        b1 = long if b1 is None else b1.merge(long, on=["Stimulus", "Subject"], how="outer", validate="1:1")
    b1 = b1.sort_values(["Stimulus", "Subject"]).set_index("Stimulus")

    # ---- behavior_2.csv: pitch matches (60 participants, separate subject IDs) -----------------
    # The release gives no mapping from the 60 pitch rows to the 68 participants ("the pitch ratings
    # only contain data from sixty participants due to it being added to the experiment at a later
    # date"), so pitch subjects get their own IDs (p01..p60) rather than a guessed link.
    b2 = to_long(pitch, "pitch_Hz", "p").sort_values(["Stimulus", "Subject"]).set_index("Stimulus")

    # ---- subjects.csv --------------------------------------------------------------------------
    subjects = pd.DataFrame({
        "Subject": [f"s{i:02d}" for i in range(1, 69)] + [f"p{i:02d}" for i in range(1, 61)],
        "source_file_set": ["shape/texture/pleasentness/L/a/b.csv"] * 68 + ["pitch.csv"] * 60,
        "source_row": list(range(1, 69)) + list(range(1, 61)),
    }).set_index("Subject")

    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)
    b1.to_csv(HERE / "behavior_1.csv", **CSV_KW)
    b2.to_csv(HERE / "behavior_2.csv", **CSV_KW)


if __name__ == "__main__":
    main()
