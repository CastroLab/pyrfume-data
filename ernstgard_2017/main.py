#!/usr/bin/env python
"""Processing workflow for ernstgard_2017.

Ernstgård L, Dwivedi AM, Lundström JN, Johanson G (2017). Measures of odor and lateralization
thresholds of acrolein, crotonaldehyde, and hexanal using a novel vapor delivery technique.
PLoS ONE 12(9): e0185479. Data: S1 File (pone.0185479.s001.xlsx), CC-BY-4.0 article.

Regenerates every [processed] file from the S1 File. Deterministic and offline (CIDs from
cids_cache.json, built with tools/pubchem_bulk.py).
"""
import hashlib
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
CSV_KW = dict(lineterminator="\n", encoding="utf-8")
RAW = "pone.0185479.s001.xlsx"
SHA = "6a1d76959e7db5ee583497f954d29418ca361bb54d6f33b88de01deccccf3fb8"
# column headers / abbreviations in the S1 File -> stimulus (compound name as in the paper)
OT_COLS = {"Acrolein, ppb": ("acrolein", "olfactometer_bag"), "Crotonaldehyde, ppb": ("crotonaldehyde", "olfactometer_bag"),
           "Hexanal, bag, ppb": ("hexanal", "olfactometer_bag"), "Hexanal, bottle, ppb": ("hexanal", "amber_bottle")}
LT_COLS = {"Acrolein, ppb": "acrolein", "Crotonaldehyde, ppb": "crotonaldehyde", "Hexanal, ppb": "hexanal"}
ABBR = {"acr": "acrolein", "cro": "crotonaldehyde", "hex": "hexanal"}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sheet(name):
    # Each sheet has an empty first row; the header is on the second row.
    df = pd.read_excel(HERE / RAW, sheet_name=name, header=1)
    return df.loc[:, ~df.columns.astype(str).str.startswith("Unnamed")]


def main():
    assert sha256(HERE / RAW) == SHA, "sha256 mismatch"
    cache = json.loads((HERE / "cids_cache.json").read_text())

    names = ["acrolein", "crotonaldehyde", "hexanal"]
    st = pd.DataFrame({"Stimulus": names})
    st["CID"] = [cache["lookups"][n]["cid"] for n in names]
    st["CID"] = st["CID"].astype("Int64")
    st["name"] = names
    st["purity"] = ["99% (Fluka/Sigma-Aldrich)", "99.5% (Sigma-Aldrich)", "98% (Merck)"]  # paper, 'Test substances'
    st["vehicle"] = "air (vapor)"
    st = st.set_index("Stimulus")
    props = cache["properties"]
    molecules = pd.DataFrame([props[str(c)] for c in sorted(st["CID"].dropna())]).set_index("CID")
    molecules = molecules[["MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]

    # behavior_1: individual odor detection thresholds (OT) and lateralization thresholds (LT), ppb.
    # A blank cell in the source means no threshold was obtained for that subject (not reached
    # within the tested range, or not tested: the amber-bottle hexanal OT was run in 10 subjects);
    # those cells are omitted rather than written as rows with blank values.
    ot, lt = sheet("OT data"), sheet("LT data")
    rows = []
    for col, (stim, method) in OT_COLS.items():
        d = ot[["Subject", col]].dropna()
        rows.append(pd.DataFrame({"Stimulus": stim, "Subject": d["Subject"].astype(int), "threshold_type": "odor_detection",
                                  "method": method, "threshold_ppb": d[col].astype(float)}))
    for col, stim in LT_COLS.items():
        d = lt[["Subject", col]].dropna()
        rows.append(pd.DataFrame({"Stimulus": stim, "Subject": d["Subject"].astype(int), "threshold_type": "lateralization",
                                  "method": "olfactometer_bag", "threshold_ppb": d[col].astype(float)}))
    b1 = pd.concat(rows).sort_values(["Stimulus", "threshold_type", "method", "Subject"]).set_index("Stimulus")

    # behavior_2: confidence ratings (50-100 %) with correctness, one row per rated trial as released
    cr = sheet("Confidence rating data")
    cr.columns = ["Subject", "Aldehyde", "confidence_pct_50_100", "correct"]
    b2 = pd.DataFrame({"Stimulus": cr["Aldehyde"].str.strip().map(ABBR), "Subject": cr["Subject"].astype(int),
                       "confidence_pct_50_100": cr["confidence_pct_50_100"].astype(int),
                       "correct": cr["correct"].map({1: True, 0: False})})
    assert b2.notna().all().all()
    b2["source_row"] = range(1, len(b2) + 1)  # order in the source sheet (sorted by confidence there)
    b2 = b2.set_index("Stimulus")

    subjects = pd.DataFrame({"Subject": sorted(set(ot["Subject"].dropna().astype(int)) | set(b2["Subject"]))})
    subjects["group"] = "healthy volunteer"
    subjects = subjects.set_index("Subject")

    molecules.to_csv(HERE / "molecules.csv", **CSV_KW)
    st.to_csv(HERE / "stimuli.csv", **CSV_KW)
    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)
    b1.to_csv(HERE / "behavior_1.csv", **CSV_KW)
    b2.to_csv(HERE / "behavior_2.csv", **CSV_KW)


if __name__ == "__main__":
    main()
