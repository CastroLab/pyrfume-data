#!/usr/bin/env python
"""QC for kittrell_2018 (STANDARDS §13): counts vs the paper, ranges, spot checks against the xlsx.
Writes qc_report.json. Offline."""
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
checks = []


def check(name, ok, detail=""):
    checks.append({"check": name, "pass": bool(ok), "detail": detail})


x = pd.read_excel(HERE / "pone.0199508.s003.xlsx", sheet_name="All data", header=None)
st = pd.read_csv(HERE / "stimuli.csv")
sj = pd.read_csv(HERE / "subjects.csv")
b1 = pd.read_csv(HERE / "behavior_1.csv")

# Paper abstract: "195 human subjects ... scheduled to receive (n = 54) or had previously received (n = 141) RYGB"
pre = int((sj.group == "awaiting_surgery").sum())
post = int(sj.group.str.startswith("post").sum())
check("n_pre_surgery_54", pre == 54, f"{pre}")
check("n_post_surgery_vs_paper_141", post == 143,
      f"{post} post-surgery rows in the sheet (paper: 141); includes 1 'Band' (gastric band, not RYGB) and 1 further row; kept as released")
check("n_stimuli_4", len(st) == 4, st.Stimulus.tolist())
check("behavior_rows_subjects_x_4", len(b1) == 4 * len(sj), f"{len(b1)}")
v = b1.sam_pleasure_1_9_low_is_pleasant.dropna()
check("range_1_9", v.between(1, 9).all(), f"min {v.min()} max {v.max()}; non-integer values: {sorted(set(v[v % 1 != 0]))} (marks between boxes)")
check("n_missing_ratings", True, b1.groupby("Stimulus").sam_pleasure_1_9_low_is_pleasant.apply(lambda s: int(s.isna().sum())).to_dict())
check("gasoline_least_pleasant", b1.groupby("Stimulus").sam_pleasure_1_9_low_is_pleasant.mean().idxmax() == "gasoline",
      b1.groupby("Stimulus").sam_pleasure_1_9_low_is_pleasant.mean().round(2).to_dict())
# spot checks
cols = {"rose": 30, "banana": 31, "coffee": 32, "gasoline": 33}
rows = x[x[0].apply(lambda a: isinstance(a, (int, float)) and not pd.isna(a) and float(a).is_integer())]
rng = np.random.default_rng(0)
bi = b1.set_index(["Stimulus", "Subject"])
spots, good = [], True
for i in rng.choice(len(rows), 8, replace=False):
    r = rows.iloc[int(i)]
    item = list(cols)[int(i) % 4]
    a = bi.loc[(item, int(r[0])), "sam_pleasure_1_9_low_is_pleasant"]
    rv = r[cols[item]]
    same = (pd.isna(a) and pd.isna(rv)) or a == rv
    good &= bool(same)
    spots.append(f"survey {int(r[0])} {item}: xlsx {rv} archive {a}")
check("behavior_spot_checks_8", good, spots)
si = sj.set_index("Subject")
spots, good = [], True
for i in rng.choice(len(rows), 5, replace=False):
    r = rows.iloc[int(i)]
    a = si.loc[int(r[0])]
    good &= bool(a.bmi_pre_surgery == r[3])
    spots.append(f"survey {int(r[0])}: BMI pre xlsx {r[3]} archive {a.bmi_pre_surgery}; sex {r[36]} -> {a.sex}")
check("subjects_spot_checks_5", good, spots)
report = {"archive": "kittrell_2018", "n_checks": len(checks), "n_pass": sum(c["pass"] for c in checks), "checks": checks}
(HERE / "qc_report.json").write_text(json.dumps(report, indent=1, ensure_ascii=False, default=str) + "\n")
print(f"{report['n_pass']}/{report['n_checks']} checks pass")
for c in checks:
    if not c["pass"]:
        print("FAIL", c["check"], c["detail"])
