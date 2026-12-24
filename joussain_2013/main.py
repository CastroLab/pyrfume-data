#!/usr/bin/env python
"""Processing workflow for joussain_2013 (Joussain, Thevenet, Rouby & Bensafi 2013, "Effect of aging on
hedonic appreciation of pleasant and unpleasant odors", PLoS ONE 8:e61376; Table 1 = Figshare 690028).

Regenerates every [processed] file in manifest.toml from Table_1.xls (the journal's Table 1 as
published on Figshare) and cids_cache.json. Deterministic and offline.

Data: per-odorant group means and SEMs of pleasantness and intensity ratings (scale 1 = not at all
pleasant/intense .. 9 = very pleasant/intense; paper Methods) for young and older adults, in
Experiment 1 (25 odorants; 19 young + 19 older) and Experiment 2 (20 odorants, EEG session). '-' in
Table 1 = odorant not used in Experiment 2 -> no row. Odorant identities, CAS numbers and dilutions
come from the paper's Methods (odorants.py).
"""
import json
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from odorants import ODORANTS  # noqa: E402

CSV_KW = dict(lineterminator="\n", encoding="utf-8")
# Table 1 column layout (verified against the three header rows below)
COLS = {(1, "pleasantness", "young"): 2, (1, "pleasantness", "old"): 3, (1, "intensity", "young"): 4,
        (1, "intensity", "old"): 5, (2, "pleasantness", "young"): 6, (2, "pleasantness", "old"): 7,
        (2, "intensity", "young"): 8, (2, "intensity", "old"): 9}
# group sizes from the paper's Methods. Exp 2: "Thirty-three participants were tested (17 young adults
# ...; 19 older subjects ...)": 17 + 19 = 36 != 33 in the paper; the group sizes are reported as printed.
N = {(1, "young"): 19, (1, "old"): 19, (2, "young"): 17, (2, "old"): 19}


def clean(v):
    return str(v).replace("<b>", "").replace("</b>", "").strip()


def main():
    t = pd.read_excel(HERE / "Table_1.xls", header=None)
    hdr = [[clean(v) for v in t.iloc[i]] for i in range(3)]
    assert hdr[0][2] == "Experiment 1" and hdr[0][6] == "Experiment 2"
    for (exp, meas, age), c in COLS.items():
        assert hdr[1][c - (c - 2) % 2] == meas.capitalize() and hdr[2][c] == ("Young" if age == "young" else "Old")
    rows = []
    for i in range(3, len(t), 2):
        code, lab_m, lab_s = clean(t.iloc[i, 0]), clean(t.iloc[i, 1]), clean(t.iloc[i + 1, 1])
        assert code in ODORANTS and lab_m == "mean" and lab_s == "sem", (code, lab_m, lab_s)
        for exp in (1, 2):
            for age in ("young", "old"):
                vals = {}
                for meas in ("pleasantness", "intensity"):
                    c = COLS[(exp, meas, age)]
                    m, s = clean(t.iloc[i, c]), clean(t.iloc[i + 1, c])
                    vals[meas] = (None, None) if m == "-" else (float(m), float(s))
                if vals["pleasantness"][0] is None and vals["intensity"][0] is None:
                    continue  # odorant not used in this experiment
                rows.append({"Stimulus": code, "experiment": exp, "age_group": age, "n_subjects": N[(exp, age)],
                             "pleasantness_mean_1_9": vals["pleasantness"][0], "pleasantness_sem": vals["pleasantness"][1],
                             "intensity_mean_1_9": vals["intensity"][0], "intensity_sem": vals["intensity"][1]})
    b = pd.DataFrame(rows).sort_values(["Stimulus", "experiment", "age_group"]).set_index("Stimulus")

    cache = json.loads((HERE / "cids_cache.json").read_text())
    st = pd.DataFrame([{"Stimulus": code, "CID": cache["lookups"][cas]["cid"], "name": name, "CAS": cas,
                        "concentration_pct_v_v": pct, "solvent": "mineral oil"}
                       for code, (name, cas, pct) in ODORANTS.items()])
    st["CID"] = st["CID"].astype("Int64")
    st = st.sort_values("Stimulus").set_index("Stimulus")
    cids = sorted(int(c) for c in st["CID"].dropna())
    mol = pd.DataFrame([cache["properties"][str(c)] for c in cids])[["CID", "MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]
    mol.set_index("CID").to_csv(HERE / "molecules.csv", **CSV_KW)
    st.to_csv(HERE / "stimuli.csv", **CSV_KW)
    b.to_csv(HERE / "behavior_1.csv", **CSV_KW)


if __name__ == "__main__":
    main()
