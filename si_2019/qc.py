#!/usr/bin/env python
"""QC for si_2019 (STANDARDS.md §13): writes qc_report.json. Run after main.py."""
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent


def main():
    raw = pd.read_csv(HERE / "data_s1.csv", dtype={"Exp_ID": str})
    st = pd.read_csv(HERE / "stimuli.csv")
    p1 = pd.read_csv(HERE / "physiology_1.csv", dtype={"exp_id": str})
    p2 = pd.read_csv(HERE / "physiology_2.csv")
    p3 = pd.read_csv(HERE / "physiology_3.csv")
    mol = pd.read_csv(HERE / "molecules.csv")
    sub = pd.read_csv(HERE / "subjects.csv")
    checks = []

    def check(name, archive, expected, ok=None, note=""):
        ok = (archive == expected) if ok is None else ok
        checks.append({"check": name, "archive": archive, "expected": expected, "pass": bool(ok), "note": note})

    conc = st.dropna(subset=["concentration_log10_dilution"])
    check("odorants", int(st["Odorant"].nunique()), 34, note="paper: 'a panel of 34 odorants'")
    check("ORNs (subjects)", len(sub), 21, note="paper: 'all 21 ORNs'")
    check("odorant x dilution pairs, 1e-8..1e-4", int((conc["concentration_log10_dilution"] >= -8).sum()), 170,
          note="paper: 'PCA across 170 odorant-concentration pairs'")
    check("extra low-dilution stimuli (1e-11..1e-9)", int((conc["concentration_log10_dilution"] < -8).sum()), 6,
          note="2-heptanone and methyl salicylate only")
    rec = raw.groupby(["Odor", "Exp_ID"]).ngroups
    check("recordings (odorant x Exp_ID)", rec, 238, note="paper Data S1 legend: 'collected from 238 recordings'")
    check("min recordings per odorant x dilution x ORN", int(p2["n_recordings"].min()), 5, ok=p2["n_recordings"].min() >= 5,
          note="paper: 'n >= 5 for each odorant type and concentration'")
    n_cells = int(raw.iloc[:, 3:].notna().sum().sum())
    check("physiology_1 rows = non-NaN cells of Data S1", len(p1), n_cells)
    check("fitted EC50 pairs", int(p3["ec50_fitted"].sum()), 259,
          note="paper Methods: 'a total of 259 odorant-ORN pairs in which some odorant response was observed'")
    check("physiology_3 rows (34 x 21)", len(p3), 714)
    check("molecules", len(mol), 34)
    check("unresolved stimuli", int(st["CID"].isna().sum()), 0)

    # Value ranges
    check("dF/F range plausible (-1 < x < 30)", [float(p1.response_dF_F.min()), float(p1.response_dF_F.max())], None,
          ok=p1.response_dF_F.min() > -1 and p1.response_dF_F.max() < 30)
    e = p3["ec50_log10_dilution"].dropna()
    check("log10 EC50 range within fitted/tested span (-12..0)", [float(e.min()), float(e.max())], None,
          ok=e.min() > -12 and e.max() < 0)

    # Trial means vs the authors' Figure 2A workbook (sheets E-8..E-4; their fill-in for the
    # extended series is skipped by comparing only pairs measured at that dilution).
    st_i = st.set_index("Stimulus")
    p2m = p2.merge(st_i[["name", "concentration_log10_dilution"]], left_on="Stimulus", right_index=True)
    maxdiff, ncmp = 0.0, 0
    for ld in range(-8, -3):
        x = pd.read_excel(HERE / "ORN_Dose_Response_Fig2A.xlsx", sheet_name=f"E{ld}", index_col=0)
        x.index = [str(s).strip("'").strip() for s in x.index]
        x.columns = [str(c).strip("'").strip() for c in x.columns]
        sel = p2m[p2m["concentration_log10_dilution"] == ld]
        for _, r in sel.iterrows():
            v = x.loc[r["name"], r["Subject"]]
            maxdiff = max(maxdiff, abs(float(v) - r["response_dF_F_mean"]))
            ncmp += 1
    check("physiology_2 means vs ORN_Dose_Response_Fig2A.xlsx: max |diff|", maxdiff, 0.0, ok=maxdiff < 1e-9,
          note=f"{ncmp} odorant x dilution x ORN means compared")

    # EC50 vs paper text: k-sd and known high-sensitivity pairs from the paper text
    # 'the long chain alcohol 1-pentanol slightly evoked activity specifically in the Or35a-ORN at a 10^-7 dilution'
    s = p2m[(p2m["name"] == "1-pentanol") & (p2m["concentration_log10_dilution"] == -7)].set_index("Subject")["response_dF_F_mean"]
    check("1-pentanol 1e-7: strongest ORN", s.idxmax(), "Or35a", note="paper Results text")
    p3m = p3.merge(st_i[["name"]], left_on="Stimulus", right_index=True)
    s = p3m[p3m["name"] == "1-pentanol"].set_index("Subject")["ec50_log10_dilution"]
    check("1-pentanol: most sensitive ORN by EC50", s.idxmin(), "Or35a")

    # Random raw spot checks (fixed seed): physiology_1 rows against data_s1.csv cells
    rng = np.random.default_rng(2019)
    odor_of = st_i["name"].to_dict()
    ld_of = st_i["concentration_log10_dilution"].to_dict()
    spots = []
    for i in rng.choice(len(p1), 8, replace=False):
        r = p1.iloc[int(i)]
        odor = odor_of[r.Stimulus]
        m = raw[(raw.Odor == odor) & (raw.Exp_ID == r.exp_id) &
                (np.isclose(np.log10(raw.Concentration), ld_of[r.Stimulus]))]
        v = float(m[r.Subject].iloc[0])
        spots.append({"Stimulus": r.Stimulus, "odor": odor, "Subject": r.Subject, "exp_id": r.exp_id,
                      "archive": float(r.response_dF_F), "raw": v, "pass": v == float(r.response_dF_F)})
    check("8 random physiology_1 rows == data_s1.csv", sum(s["pass"] for s in spots), 8, note=json.dumps(spots))
    ec = pd.read_csv(HERE / "log_10_EC50.csv", index_col=0)
    ec.index = [s.strip("'").strip() for s in ec.index]
    ec.columns = [c.strip("'") for c in ec.columns]
    spots = []
    for i in rng.choice(np.flatnonzero(p3m.ec50_fitted), 6, replace=False):
        r = p3m.iloc[int(i)]
        v = float(ec.loc[r["name"], r.Subject])
        spots.append({"odor": r["name"], "Subject": r.Subject, "archive": float(r.ec50_log10_dilution), "raw": v,
                      "pass": v == float(r.ec50_log10_dilution)})
    check("6 random physiology_3 rows == log_10_EC50.csv", sum(s["pass"] for s in spots), 6, note=json.dumps(spots))

    # CID spot checks: all 34, name in stimuli vs PubChem IUPAC/name
    m = st.drop_duplicates("Odorant").merge(mol, on="CID", suffixes=("", "_pubchem"))
    cid_rows = [{"odorant": r["name"], "paper_name": r["paper_name"], "CAS": r["CAS"], "CID": int(r.CID),
                 "pubchem_name": r["name_pubchem"], "IUPACName": r.IUPACName, "SMILES": r.IsomericSMILES}
                for _, r in m.iterrows()]

    out = {"archive": "si_2019", "all_pass": all(c["pass"] for c in checks), "checks": checks,
           "cid_review": cid_rows,
           "cid_review_note": "All 34 reviewed by name/structure. CAS lookups single-hit except menthol "
                              "(89-78-1: 8 CIDs; name 'menthol' selects 1254, stereo-unspecified, consistent "
                              "with the racemic CAS). 4-methylcyclohexanol: printed CAS 5899-91-3 invalid, "
                              "resolved by name (CID 11524, cis/trans unspecified as in source). "
                              "(1R)-(-)-myrtenal: printed CAS 18484-69-6 invalid; corrected CAS 18486-69-6 -> "
                              "CID 1201529 ((1R,5S)), confirmed by synonym '(-)-myrtenal'. Linalool 6549 and "
                              "menthol 1254 are stereo-unspecified because the source CAS numbers are."}
    (HERE / "qc_report.json").write_text(json.dumps(out, indent=1, sort_keys=False, ensure_ascii=False) + "\n")
    for c in checks:
        print("PASS" if c["pass"] else "FAIL", c["check"], c["archive"], c["expected"])


if __name__ == "__main__":
    main()
