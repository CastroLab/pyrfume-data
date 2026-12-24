#!/usr/bin/env python
"""QC for ferdenzi_2020 (STANDARDS §13). Compares processed tables with the raw sheets and with the
authors' own 'Processed data' sheets; writes qc_report.json. Offline."""
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
checks = []


def check(name, ok, detail=""):
    checks.append({"check": name, "pass": bool(ok), "detail": str(detail)})


st = pd.read_csv(HERE / "stimuli.csv")
sj = pd.read_csv(HERE / "subjects.csv")
b1 = pd.read_csv(HERE / "behavior_1.csv")
b2 = pd.read_csv(HERE / "behavior_2.csv")
rat = pd.read_excel(HERE / "OdorRatings.xlsx", sheet_name="Raw data")
des = pd.read_excel(HERE / "OdorQualitativeDescriptors.xlsx", sheet_name="Raw data")

# Counts stated in the Readme sheets: "Raters : N=33 (17 females, 16 males)", "Donors : N=32 (16 females, 16 males)"
check("n_raters_33", len(sj) == 33, sj["sex"].value_counts().to_dict())
check("raters_17f_16m", (sj["sex"] == "female").sum() == 17 and (sj["sex"] == "male").sum() == 16, "")
donors = st.drop_duplicates("donor")
check("n_donors_32_16f_16m", len(donors) == 32 and (donors.donor_sex == "female").sum() == 16, donors.donor_sex.value_counts().to_dict())
check("n_stimuli_64", len(st) == 64, "32 donors x {axilla, head}")
check("each_rater_16_opposite_sex_donors_x2_sites", (b1.groupby("Subject").size() == 32).all(), "")
m = b1.merge(st, on="Stimulus").merge(sj, on="Subject")
check("opposite_sex_design", (m["donor_sex"] != m["sex"]).all(), "female raters rated male samples and vice versa")
check("behavior_1_rows", len(b1) == len(rat) // 2 == 1056, f"{len(b1)} rows = {len(rat)} raw responses / 2 questions")
check("behavior_2_rows", len(b2) == len(des) * 22 == 23232, f"{len(b2)} = {len(des)} raw rows x 22 descriptors")
n_missing = int(rat["Response(0-100)"].isna().sum())
check("missing_ratings_kept_blank", int(b1[["attractiveness_0_100", "intensity_0_100"]].isna().sum().sum()) == n_missing,
      f"{n_missing} blank responses in source")
check("selected_count", int(b2["selected"].sum()) == int((des.iloc[:, 6:] == 1).sum().sum()), f"{int(b2['selected'].sum())} descriptor choices")
vals = b1[["attractiveness_0_100", "intensity_0_100"]].to_numpy().ravel()
vals = vals[~np.isnan(vals)]
check("rating_range_0_100", ((vals >= 0) & (vals <= 100)).all() and np.allclose(vals * 7, np.round(vals * 7)), f"min {vals.min()} max {vals.max()}; all multiples of 100/700")

# Reproduce the authors' 'Processed data' sheet (mean by donor and stimulus type)
pr = pd.read_excel(HERE / "OdorRatings.xlsx", sheet_name="Processed data", header=None).iloc[2:34]
pr.columns = ["donor", "attr_axilla", "attr_head", "int_axilla", "int_head"]
mean = m.groupby(["donor", "body_site"])[["attractiveness_0_100", "intensity_0_100"]].mean().unstack()
diffs = []
for _, r in pr.iterrows():
    for col, (q, s) in {"attr_axilla": ("attractiveness_0_100", "axilla"), "attr_head": ("attractiveness_0_100", "head"),
                        "int_axilla": ("intensity_0_100", "axilla"), "int_head": ("intensity_0_100", "head")}.items():
        diffs.append(abs(float(r[col]) - mean.loc[r["donor"], (q, s)]))
check("reproduces_processed_ratings_sheet", max(diffs) < 1e-9, f"128 donor x site x scale means; max abs diff {max(diffs):.2e}")

# Reproduce TABLE A (descriptor counts per donor) of both 'Processed data' descriptor sheets
cnt = b2[b2.selected].merge(st, on="Stimulus").groupby(["body_site", "donor", "raw_descriptor"]).size()
for sheet, site in [("Processed data - axilla", "axilla"), ("Processed data - head", "head")]:
    x = pd.read_excel(HERE / "OdorQualitativeDescriptors.xlsx", sheet_name=sheet, header=None)
    tab = x.iloc[4:36, :23]
    tab.columns = ["donor"] + list(x.iloc[3, 1:23])
    bad = 0
    for _, r in tab.iterrows():
        for d in tab.columns[1:]:
            bad += int(r[d]) != int(cnt.get((site, r["donor"], d), 0))
    check(f"reproduces_table_A_{site}", bad == 0, f"32 donors x 22 descriptors; {bad} mismatches")

# Random row spot checks (seeded)
rng = np.random.default_rng(20261223)
ok = []
for i in rng.choice(len(rat), 10, replace=False):
    r = rat.iloc[i]
    sid = f"{r.Donor}_{r.StimType.lower()}"
    col = "attractiveness_0_100" if r.Question.strip() == "Attractiveness" else "intensity_0_100"
    v = b1[(b1.Stimulus == sid) & (b1.Subject == r.RaterNumber)][col].iloc[0]
    ok.append((pd.isna(v) and pd.isna(r["Response(0-100)"])) or np.isclose(v, r["Response(0-100)"]))
check("spot_behavior_1", all(ok), f"{sum(ok)}/10")
ok = []
for i in rng.choice(len(des), 10, replace=False):
    r = des.iloc[i]
    sid = f"{r.Donor}_{r.StimType.lower()}"
    sel = b2[(b2.Stimulus == sid) & (b2.Subject == r.RaterNumber)].set_index("raw_descriptor")["selected"]
    ok.append(all(sel[c] == (r[c] == 1) for c in des.columns[6:]))
check("spot_behavior_2", all(ok), f"{sum(ok)}/10 rater x sample rows (22 descriptors each)")
ok = [sj.set_index("Subject").loc[r.RaterNumber, "age_years"] == r.RaterAge
      and sj.set_index("Subject").loc[r.RaterNumber, "raw_RaterSexPill"] == r.RaterSexPill
      for _, r in rat.iloc[rng.choice(len(rat), 10, replace=False)].iterrows()]
check("spot_subjects", all(ok), f"{sum(ok)}/10")

report = {"archive": "ferdenzi_2020", "n_checks": len(checks), "n_pass": sum(c["pass"] for c in checks), "checks": checks}
(HERE / "qc_report.json").write_text(json.dumps(report, indent=1) + "\n", encoding="utf-8")
for c in checks:
    print(("PASS " if c["pass"] else "FAIL ") + c["check"], c["detail"])
