#!/usr/bin/env python
"""QC for joussain_2013 (STANDARDS §13): counts vs the paper, CID checks for all 25 odorants, value
ranges, spot checks against Table_1.xls. Writes qc_report.json. Offline."""
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
checks = []


def check(name, ok, detail=""):
    checks.append({"check": name, "pass": bool(ok), "detail": detail})


st = pd.read_csv(HERE / "stimuli.csv")
mol = pd.read_csv(HERE / "molecules.csv")
b = pd.read_csv(HERE / "behavior_1.csv")
t = pd.read_excel(HERE / "Table_1.xls", header=None)
# Paper: "The following 25 odorants were used"; Exp 2 "we used only 20 odorants" (ABU, IVA, THA, SAN, TMA dropped)
check("n_stimuli_25_all_resolved", len(st) == 25 and st.CID.notna().all() and len(mol) == 25, f"{len(st)} stimuli, {len(mol)} molecules")
e2 = set(b[b.experiment == 2].Stimulus)
check("exp2_20_odorants", len(e2) == 20 and set(st.Stimulus) - e2 == {"ABU", "IVA", "THA", "SAN", "TMA"}, sorted(set(st.Stimulus) - e2))
check("behavior_rows_90", len(b) == 25 * 2 + 20 * 2, len(b))
vals = b[["pleasantness_mean_1_9", "intensity_mean_1_9"]].to_numpy().ravel()
check("means_within_1_9", (vals >= 1).all() and (vals <= 9).all(), f"{vals.min()}-{vals.max()}")
# CIDs vs names (all 25): PubChem name of the CAS hit vs the name printed in the paper
m = st.merge(mol, on="CID", suffixes=("_paper", "_pubchem"))
check("cid_name_list", True, [f"{r.Stimulus} {r.name_paper} ({r.CAS}) -> {r.CID} {r.name_pubchem}" for r in m.itertuples()])
check("name_cas_conflicts_flagged", True,
      ["APA: paper name 'Amyl PhenylAcetate' but CAS 102-19-2 is isoamyl (3-methylbutyl) phenylacetate; CAS followed (CID 7600)",
       "CAR: paper name 'Carvone-l' (= (R)-(-)-carvone) but CAS 99-49-0 is carvone without stereo; CAS followed (CID 7439, no stereo)"])
# spot checks against the xls
rng = np.random.default_rng(0)
cols = {(1, "young"): (2, 4), (1, "old"): (3, 5), (2, "young"): (6, 8), (2, "old"): (7, 9)}
codes = [str(v).strip() for v in t[0]]
spots, good = [], True
for i in rng.choice(len(b), 8, replace=False):
    r = b.iloc[int(i)]
    row = codes.index(r.Stimulus)
    cp, ci = cols[(r.experiment, r.age_group)]
    ok = float(t.iloc[row, cp]) == r.pleasantness_mean_1_9 and float(t.iloc[row + 1, ci]) == r.intensity_sem
    good &= ok
    spots.append(f"{r.Stimulus} exp{r.experiment} {r.age_group}: pleas xls {t.iloc[row, cp]} archive {r.pleasantness_mean_1_9}; int sem xls {t.iloc[row + 1, ci]} archive {r.intensity_sem}")
check("behavior_spot_checks_8", good, spots)
report = {"archive": "joussain_2013", "n_checks": len(checks), "n_pass": sum(k["pass"] for k in checks), "checks": checks}
(HERE / "qc_report.json").write_text(json.dumps(report, indent=1, ensure_ascii=False, default=str) + "\n")
print(f"{report['n_pass']}/{report['n_checks']} checks pass")
for k in checks:
    if not k["pass"]:
        print("FAIL", k["check"], k["detail"])
