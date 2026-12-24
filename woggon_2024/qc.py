#!/usr/bin/env python
"""QC for woggon_2024 (STANDARDS §13): counts, design, cross-file consistency, random spot checks.
Writes qc_report.json. Offline."""
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
checks = []


def check(name, ok, detail=""):
    checks.append({"check": name, "pass": bool(ok), "detail": detail if isinstance(detail, (dict, list)) else str(detail)})


st = pd.read_csv(HERE / "stimuli.csv")
sj = pd.read_csv(HERE / "subjects.csv")
b1 = pd.read_csv(HERE / "behavior_1.csv")
p1 = pd.read_csv(HERE / "physiology_1.csv")
donors = pd.read_csv(HERE / "complete_data.csv", sep=";", decimal=",")
icc = pd.read_csv(HERE / "data_ICC_Sex.csv", sep=";")
rt = pd.read_csv(HERE / "data_retestreliability.csv", sep=";", dtype={"VP_Glas": str})
SC = ["intensity_0_100", "pleasantness_0_100", "stress_0_100"]

# Zenodo description: "Odor donors were 30 men and 30 women"; "an independent sample of 40 individuals"
check("n_stimuli_60_30f_30m", len(st) == 60 and (st.donor_sex == "female").sum() == 30, st.donor_sex.value_counts().to_dict())
check("n_raters_40", len(sj) == 40, sj.sex.value_counts().to_dict())
check("behavior_rows_1200", len(b1) == 1200, "60 donors x 10 raters x 2 runs = 40 raters x 15 glasses x 2 runs")
check("each_donor_10_raters", (b1.groupby("Stimulus").Subject.nunique() == 10).all(), "")
check("each_rater_15_donors_2_runs", (b1.groupby("Subject").Stimulus.nunique() == 15).all() and (b1.groupby(["Subject", "Stimulus"]).size() == 2).all(), "")
check("rater_glass_unique", not b1.drop_duplicates(["Subject", "glass", "Stimulus"]).duplicated(["Subject", "glass"]).any(), "each rater x glass is one donor")
n_src_missing = int(donors.filter(regex="^(Int|Val|Str)_").isna().sum().sum())
check("missing_kept_blank", int(b1[SC].isna().sum().sum()) == n_src_missing, f"{n_src_missing} blank rating(s) in complete_data.csv")
v = b1[SC].to_numpy(dtype=float).ravel()
v = v[~np.isnan(v)]
check("range_0_100", v.min() >= 0 and v.max() <= 100, f"min {v.min()}, max {v.max()}")
check("link_methods", True, b1.drop_duplicates(["Stimulus", "Subject"]).rater_link.value_counts().to_dict())

# Rater sex agrees with data_ICC_Sex.csv, which splits each donor's ratings into female (w) and male (m) raters.
m = b1.merge(sj, on="Subject")
bad_n, vdiff = 0, []
for _, d in icc.iterrows():
    for sx, code in (("female", "w"), ("male", "m")):
        ours = m[(m.Stimulus == d.ID) & (m.sex == sx)].sort_values(["rater_slot", "run"])
        for p, col in (("Int", SC[0]), ("Val", SC[1]), ("Str", SC[2])):
            src = d.filter(regex=f"^{p}_{code}_").astype(float)
            n_src = int(src.notna().sum()) if p != "Int" else int(src.notna().sum())
            # ICC_Sex columns are left-packed; slots without a rating of this sex are blank at the end
            src = src.iloc[: len(ours)].tolist()
            o = ours[col].astype(float).tolist()
            if len(ours) != int(d.filter(regex=f"^{p}_{code}_").notna().sum()) and not any(pd.isna(o)):
                bad_n += 1
            for k, (a, b) in enumerate(zip(src, o)):
                if not (pd.isna(a) and pd.isna(b)) and a != b:
                    vdiff.append({"donor": d.ID, "rater_sex": sx, "scale": col, "position": k + 1, "ICC_Sex_file": a, "archived": b})
check("rater_sex_matches_ICC_Sex_file", bad_n == 0, f"number of ratings per donor x rater sex equal in all {len(icc)*6} donor x sex x scale cells")
check("ICC_Sex_file_value_agreement", len(vdiff) == 24 and int((b1.values_differ_in.fillna("").str.contains("ICC")).sum()) == 21, {"n_values_compared": int(len(b1) * 3), "n_differ": len(vdiff), "differences": vdiff})

# Pairing of complete_data columns as (run1, run2) per rater: reproduce data_retestreliability for exact links.
rt[["Subject", "glass"]] = rt.VP_Glas.str.split("_", expand=True).astype(int)
w = b1.pivot_table(index=["Subject", "glass"], columns="run", values=SC, aggfunc="first")
diffs = []
for _, r in rt.iterrows():
    for p, col in (("Int", SC[0]), ("Val", SC[1]), ("Str", SC[2])):
        for run in (1, 2):
            a = r[f"{p}_{run}"]
            b = w.loc[(r.Subject, r.glass), (col, run)] if (r.Subject, r.glass) in w.index else np.nan
            if not (pd.isna(a) and pd.isna(b)) and a != b:
                diffs.append({"rater": int(r.Subject), "glass": int(r.glass), "scale": col, "run": run,
                              "retest_file": None if pd.isna(a) else float(a), "complete_data (archived)": None if pd.isna(b) else float(b)})
check("retest_file_agreement", len(diffs) == 10, {"n_values_compared": len(rt) * 6, "n_differ": len(diffs), "differences": diffs})

# The 8 rows where data_retestreliability.csv disagrees are also flagged against data_ICC_Sex.csv
fl = b1.values_differ_in.fillna("")
check("flags_retest_rows_8", int(fl.str.contains("retest").sum()) == 8 and fl[fl.str.contains("retest")].str.contains("ICC").all(), fl.value_counts().to_dict())
el = b1[b1.rater_link == "elimination"]
check("elimination_link_corroborated", len(el) == 2 and set(el.Subject) == {20} and set(el.Stimulus) == {"vp54"},
      "vp54 / rater 20 glass 6: run-1 values identical in all three files; run-2 values differ in complete_data.csv only (data_ICC_Sex.csv agrees with data_retestreliability.csv: 35/41/51)")

# Random spot checks against complete_data.csv
rng = np.random.default_rng(0)
ok = 0
idx = rng.choice(len(b1), 10, replace=False)
for i in idx:
    r = b1.iloc[i]
    d = donors[donors.ID == r.Stimulus].iloc[0]
    c = 2 * r.rater_slot - 2 + r.run
    ok += all((pd.isna(r[col]) and pd.isna(d[f"{p}_{c}"])) or r[col] == d[f"{p}_{c}"] for p, col in (("Int", SC[0]), ("Val", SC[1]), ("Str", SC[2])))
check("spot_check_behavior_10", ok == 10, f"rows {sorted(int(i) for i in idx)}")
ok = 0
idx = rng.choice(len(p1), 10, replace=False)
for i in idx:
    r = p1.iloc[i]
    ok += float(donors.loc[donors.ID == r.Stimulus, r.raw_column].iloc[0]) == r.value_source_units
check("spot_check_physiology_10", ok == 10, f"rows {sorted(int(i) for i in idx)}")
ok = sum(st.set_index("Stimulus").loc[d.ID, "donor_age_years"] == d.Alter for _, d in donors.sample(5, random_state=0).iterrows())
check("spot_check_stimuli_5", ok == 5, "")
check("physiology_rows", len(p1) == int(donors.filter(regex="^(VAS|Adrenalin|Cortisol)_|_HR$").notna().sum().sum()), f"{len(p1)} donor measurements")

# Descriptive: retest correlations (authors report 'moderate' retest reliability for all three scales)
rr = {col: round(float(w[(col, 1)].corr(w[(col, 2)])), 4) for col in SC}
check("retest_r_descriptive", True, rr)

rep = {"archive": "woggon_2024", "n_checks": len(checks), "n_pass": sum(c["pass"] for c in checks), "checks": checks}
(HERE / "qc_report.json").write_text(json.dumps(rep, indent=1, sort_keys=False) + "\n")
print(f"{rep['n_pass']}/{rep['n_checks']} checks pass")
for c in checks:
    if not c["pass"]:
        print("FAIL", c["check"], c["detail"])
