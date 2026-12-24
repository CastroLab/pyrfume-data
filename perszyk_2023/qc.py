#!/usr/bin/env python
"""QC for perszyk_2023: reconcile processed tables with the dataset documentation and raw file. Writes qc_report.json."""
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
checks = []


def check(name, expected, observed, ok=None, note=""):
    ok = (expected == observed) if ok is None else bool(ok)
    checks.append({"check": name, "expected": expected, "observed": observed, "pass": ok, "note": note})


raw = pd.read_csv(HERE / "participants.tsv", sep="\t")
st = pd.read_csv(HERE / "stimuli.csv")
sb = pd.read_csv(HERE / "subjects.csv")
b = pd.read_csv(HERE / "behavior_1.csv")
mol = pd.read_csv(HERE / "molecules.csv")

# README: "Contents of the Dataset: 47 participants"
check("n_subjects (README: 47 participants)", 47, len(sb))
check("n_stimuli (rose, cookie)", 2, len(st))
check("behavior rows = 47 x 2", 94, len(b))
check("no missing values in behavior", 0, int(b.isna().sum().sum()))
# Scales from participants.json
rng_ok = {
    "threshold_bottle_1_16": (1, 16),
    "intensity_log10_gLMS": (np.log10(1e-9), 2.0),   # gLMS 0-100 -> log10 at most 2
    "familiarity_0_1": (0, 1),
    "liking_LHS_neg100_pos100": (-100, 100),
    "edibility_0_1": (0, 1),
}
for c, (lo, hi) in rng_ok.items():
    check(f"{c} within [{lo:g}, {hi:g}]", True, bool(b[c].between(lo, hi).all()), note=f"{b[c].min()}..{b[c].max()}")
check("rose -> CID 6054 (2-phenylethanol), cookie unresolved", [6054, None],
      [int(st.loc[st.Stimulus == "rose", "CID"].item()), None if pd.isna(st.loc[st.Stimulus == "cookie", "CID"].item()) else 1])
check("molecules.csv = {6054}", [6054], mol.CID.tolist())
check("subjects sex counts", {"female": 23, "male": 24}, sb.sex.value_counts().sort_index().to_dict())

# Spot checks: every behaviour cell equals the raw participants.tsv value (full comparison) + 6 random rows recorded
cols = {"threshold_bottle_1_16": "odor_threshold", "intensity_log10_gLMS": "odor_intensity",
        "familiarity_0_1": "odor_familiarity", "liking_LHS_neg100_pos100": "odor_liking", "edibility_0_1": "odor_edibility"}
r = raw.set_index("participant_id")
mism = 0
for _, row in b.iterrows():
    for c, suf in cols.items():
        if r.loc[row.Subject, f"{row.Stimulus}_{suf}"] != row[c]:
            mism += 1
check("all 470 behaviour cells equal raw participants.tsv", 0, mism)
rs = np.random.default_rng(0)
spots = []
for i in sorted(rs.choice(len(b), 6, replace=False).tolist()):
    row = b.iloc[i]
    rawv = {f"{row.Stimulus}_{suf}": r.loc[row.Subject, f"{row.Stimulus}_{suf}"] for suf in cols.values()}
    spots.append({"row": row.to_dict(), "raw": rawv,
                  "pass": all(rawv[f"{row.Stimulus}_{s}"] == row[c] for c, s in cols.items())})

report = {"archive": "perszyk_2023", "checks": checks, "spot_checks": spots,
          "n_pass": sum(c["pass"] for c in checks), "n_checks": len(checks)}
(HERE / "qc_report.json").write_text(json.dumps(report, indent=1, default=lambda x: x.item() if hasattr(x, "item") else str(x)) + "\n")
for c in checks:
    print("PASS" if c["pass"] else "FAIL", c["check"], c["observed"])
print(f"{report['n_pass']}/{report['n_checks']} checks pass")
