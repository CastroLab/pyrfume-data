#!/usr/bin/env python
"""Processing workflow for yao_2020.

Yao F, Ye Y, Zhou W (2020). Nasal airflow engages central olfactory processing and shapes olfactory
percepts. Proc R Soc B 287: 20201772. Data: electronic supplementary material
rspb20201772_si_002.xlsx on figshare (10.6084/m9.figshare.13106681, CC BY 4.0).

Four experiments (36 participants each) with unilateral presentation of phenylethyl alcohol (PEA),
guaiacol (GUA) and indole (IND): per participant x odor x condition the perceived intensity (100-unit
VAS), averaged odor flow rate and nasal pressure in the exposed nostril, and self-rated sniff vigor
(10-point). Experiment 4 adds nasal partitioning ratios before/after saline or tetracaine.
Regenerates every [processed] file from the xlsx. Deterministic and offline (CIDs from cids_cache.json).
"""
import hashlib
import json
import re
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
CSV_KW = dict(lineterminator="\n", encoding="utf-8")
RAW = "rspb20201772_si_002.xlsx"
SHA = "7bc95e06221ece645c5da5df45b3e021d21fcd4c62c564898f4e4ab6d720e2ae"
ODORS = {"PEA": "phenylethyl alcohol", "GUA": "guaiacol", "IND": "indole"}
# Condition codes in the column names (legend rows at the bottom of each sheet + paper Methods)
COND = {"norm": "normal_sniffing", "otr.nos.clsd": "other_nostril_closed_mouth_open",
        "otr.nos.add.air": "air_blown_into_other_nostril", "cl.hand.add.air": "air_blown_onto_contralateral_hand",
        "pre.SAL": "before_saline", "post.SAL": "after_saline", "pre.TTC": "before_tetracaine", "post.TTC": "after_tetracaine"}
MEAS = {"int": "intensity_0_100", "flow": "odor_flow_rate", "press": "nasal_pressure", "vigor": "sniff_vigor_1_10"}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    assert sha256(HERE / RAW) == SHA, "sha256 mismatch"
    cache = json.loads((HERE / "cids_cache.json").read_text())
    sheets = pd.read_excel(HERE / RAW, sheet_name=None)

    st = pd.DataFrame({"Stimulus": list(ODORS) + ["NONE"]})
    st["CID"] = [cache["lookups"][ODORS[k]]["cid"] if k in ODORS else None for k in st["Stimulus"]]
    st["CID"] = st["CID"].astype("Int64")
    st["name"] = [ODORS.get(k, "no odor (nasal partitioning ratio measurement, Experiment 4)") for k in st["Stimulus"]]
    # Paper, 'Olfactory stimuli': "phenylethyl alcohol (PEA ... 1% v/v in propylene glycol), guaiacol (... 1% v/v
    # in propylene glycol) and indole (... 2% m/v in propylene glycol)"
    st["concentration_pct_v_v"] = [1.0, 1.0, None, None]
    st["concentration_pct_m_v"] = [None, None, 2.0, None]
    st["solvent"] = ["propylene glycol"] * 3 + [None]
    st = st.set_index("Stimulus")
    props = cache["properties"]
    molecules = pd.DataFrame([props[str(c)] for c in sorted(st["CID"].dropna())]).set_index("CID")
    molecules = molecules[["MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]

    subj, b1, b2 = [], [], []
    for sheet, df in sheets.items():
        exp = int(re.search(r"(\d)", sheet).group(1))
        df = df[df["subject.ID"].astype(str).str.match(r"^S\d+$")].copy()  # drop the legend rows
        assert len(df) == 36, (sheet, len(df))
        df["Subject"] = f"E{exp}_" + df["subject.ID"]
        s = pd.DataFrame({"Subject": df["Subject"], "experiment": exp, "age_years": df["age"].astype(int),
                          "sex": df["gender"].map({"F": "female", "M": "male"})})
        if exp == 4:
            s["treated_nostril"] = df["nostril"].map({"L": "left", "R": "right"})
            s["day_order"] = df["order"].str.replace("SAL", "saline").str.replace("TTC", "tetracaine").str.replace(" -> ", "_then_")
        subj.append(s)
        for col in df.columns:
            m = re.match(r"^(PEA|GUA|IND)\.(.+)\.(int|flow|press|vigor)$", col)
            if m:
                b1.append(pd.DataFrame({"Stimulus": m.group(1), "Subject": df["Subject"], "experiment": exp,
                                        "condition": COND[m.group(2)], "measure": MEAS[m.group(3)], "value": df[col].astype(float)}))
            m = re.match(r"^NPR\.(a|p)\.(pre|post)\.(SAL|TTC)$", col)
            if m:
                b2.append(pd.DataFrame({"Stimulus": "NONE", "Subject": df["Subject"], "experiment": exp,
                                        "condition": COND[f"{m.group(2)}.{m.group(3)}"],
                                        "measure": {"a": "npr_actual", "p": "npr_perceived"}[m.group(1)], "value": df[col].astype(float)}))
    subjects = pd.concat(subj).set_index("Subject").sort_index()
    # Wide -> long by measure, then back to one row per subject x odor x condition with the four
    # measures as columns (they come from the same trials).
    b1 = pd.concat(b1).pivot_table(index=["Stimulus", "Subject", "experiment", "condition"], columns="measure", values="value", aggfunc="first").reset_index()
    b1 = b1[["Stimulus", "Subject", "experiment", "condition", "intensity_0_100", "odor_flow_rate", "nasal_pressure", "sniff_vigor_1_10"]]
    b1 = b1.sort_values(["Stimulus", "Subject", "condition"]).set_index("Stimulus")
    b2 = pd.concat(b2).pivot_table(index=["Stimulus", "Subject", "experiment", "condition"], columns="measure", values="value", aggfunc="first").reset_index()
    b2 = b2[["Stimulus", "Subject", "experiment", "condition", "npr_actual", "npr_perceived"]].sort_values(["Subject", "condition"]).set_index("Stimulus")

    molecules.to_csv(HERE / "molecules.csv", **CSV_KW)
    st.to_csv(HERE / "stimuli.csv", **CSV_KW)
    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)
    b1.to_csv(HERE / "behavior_1.csv", **CSV_KW)
    b2.to_csv(HERE / "behavior_2.csv", **CSV_KW)


if __name__ == "__main__":
    main()
