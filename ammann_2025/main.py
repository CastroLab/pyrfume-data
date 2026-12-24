#!/usr/bin/env python
"""Processing workflow for ammann_2025 (Zenodo 15053174; Ammann et al., "Motor Cortex Disinhibition
Correlates with Olfactory Dysfunction in Parkinson's Disease", Mov Disord 2025, doi:10.1002/mds.30171).

Regenerates every [processed] file in manifest.toml from SST-12_Data.xlsx, a byte-exact member of the
Zenodo archive "RAW data.zip" (282 MB; kept remote, see manifest [raw]). Deterministic and offline;
no molecules (the stimuli are Sniffin' Sticks pens).

Item identities: the sheet labels items 'SNIFF It1'..'SNIFF It12' only. The paper (§2.3) used the
Sniffin' Sticks Screening 12 test (SST-12, Burghart). Its 12 pens are, in kit order: orange, leather,
cinnamon, peppermint, banana, lemon, licorice, coffee, cloves, pineapple, rose, fish (e.g. PMC10468858,
Methods: "namely orange, leather, cinnamon, peppermint, banana, lemon, licorice, coffee, cloves,
pineapple, rose and fish"). We ASSUME It1..It12 follow that pen order (stimuli.csv keeps
source_column so the mapping is auditable).
"""
import hashlib
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
CSV_KW = dict(lineterminator="\n", encoding="utf-8")
SRC = HERE / "SST-12_Data.xlsx"
SRC_SHA256 = "aeca82fa899326847ed57cdff20ed24a670b8eabd7a02eb9a4b4daa9e840b9b9"
PENS = ["orange", "leather", "cinnamon", "peppermint", "banana", "lemon", "licorice", "coffee",
        "cloves", "pineapple", "rose", "fish"]
KIT = "sst12_kit"


def main():
    assert hashlib.sha256(SRC.read_bytes()).hexdigest() == SRC_SHA256
    x = pd.read_excel(SRC)
    assert x["PD CODE"].is_unique
    items = [f"SNIFF It{i}" for i in range(1, 13)]

    st = pd.DataFrame({"Stimulus": PENS, "name": PENS, "pen_number": range(1, 13), "source_column": items})
    st["stimulus_type"] = "Sniffin' Sticks Screening 12 identification pen"
    kit = pd.DataFrame([{"Stimulus": KIT, "name": "Sniffin' Sticks Screening 12 test (all 12 pens; total score)",
                         "pen_number": pd.NA, "source_column": "SNIFF TOTAL",
                         "stimulus_type": "Sniffin' Sticks Screening 12 test kit"}])
    st = pd.concat([st, kit], ignore_index=True)
    st["pen_number"] = st["pen_number"].astype("Int64")
    st.set_index("Stimulus").to_csv(HERE / "stimuli.csv", **CSV_KW)

    sj = pd.DataFrame({
        "Subject": x["PD CODE"].astype(str).str.strip(),
        "group": x["GROUP PD_HC"].map({"PD": "parkinsons_disease", "HC": "healthy_control"}),
        "mds_updrs_iii_off": x["PD UPDRS OFF"].astype("Int64"),
        "rmt_more_affected_source_units": x["RMT MA"].astype("Int64"),
        "rmt_less_affected_source_units": x["RMT LA"].astype("Int64"),
        "rmt_nondominant_source_units": x["RMT Ndom"].astype("Int64"),
        "rmt_dominant_source_units": x["RMT Dom"].astype("Int64"),
    })
    assert sj["group"].notna().all()
    sj.set_index("Subject").sort_index().to_csv(HERE / "subjects.csv", **CSV_KW)

    # behavior_1: item level, only where the item was recorded (12 patients have totals only)
    long = x.melt(id_vars=["PD CODE"], value_vars=items, var_name="source_column", value_name="v").dropna(subset=["v"])
    assert set(long["v"]) <= {0, 1}
    long["Stimulus"] = long["source_column"].map(dict(zip(items, PENS)))
    long["Subject"] = long["PD CODE"].astype(str).str.strip()
    long["correct"] = long["v"].astype(int).astype(bool)
    b1 = long[["Stimulus", "Subject", "correct"]].sort_values(["Subject", "Stimulus"])
    b1["Stimulus"] = pd.Categorical(b1["Stimulus"], PENS)
    b1 = b1.sort_values(["Subject", "Stimulus"]).astype({"Stimulus": str})
    b1.set_index("Stimulus").to_csv(HERE / "behavior_1.csv", **CSV_KW)

    # behavior_2: SST-12 total score per subject (all 80)
    ok = x[items].notna().all(axis=1)
    assert (x.loc[ok, items].sum(axis=1) == x.loc[ok, "SNIFF TOTAL"]).all()  # totals agree with items
    b2 = pd.DataFrame({"Stimulus": KIT, "Subject": sj["Subject"], "sst12_correct_0_12": x["SNIFF TOTAL"].astype(int),
                       "items_available": ok.values})
    b2.sort_values("Subject").set_index("Stimulus").to_csv(HERE / "behavior_2.csv", **CSV_KW)


if __name__ == "__main__":
    main()
