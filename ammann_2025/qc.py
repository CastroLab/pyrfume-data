#!/usr/bin/env python
"""QC for ammann_2025 (STANDARDS §13): counts vs the paper, totals vs items, spot checks. Writes qc_report.json."""
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
checks = []


def check(name, ok, detail=""):
    checks.append({"check": name, "pass": bool(ok), "detail": detail})


x = pd.read_excel(HERE / "SST-12_Data.xlsx")
sj = pd.read_csv(HERE / "subjects.csv")
b1 = pd.read_csv(HERE / "behavior_1.csv")
b2 = pd.read_csv(HERE / "behavior_2.csv")
st = pd.read_csv(HERE / "stimuli.csv")
# Paper §2.1: "45 patients ... and 35 ... healthy controls"; §2.3: "SST-12 subitems were available for 33 patients and all 35 healthy controls"
g = sj.group.value_counts().to_dict()
check("n_subjects_45_pd_35_hc", g == {"parkinsons_disease": 45, "healthy_control": 35}, g)
avail = b1.merge(sj, on="Subject").groupby("group").Subject.nunique().to_dict()
check("item_level_33_pd_35_hc", avail == {"parkinsons_disease": 33, "healthy_control": 35}, avail)
check("behavior_1_rows_68x12", len(b1) == 68 * 12, len(b1))
check("behavior_2_rows_80", len(b2) == 80 and b2.sst12_correct_0_12.between(0, 12).all(),
      f"range {b2.sst12_correct_0_12.min()}-{b2.sst12_correct_0_12.max()}")
tot = b1.groupby("Subject").correct.sum()
m = b2.set_index("Subject").loc[tot.index, "sst12_correct_0_12"]
check("item_sums_equal_totals", (tot == m).all(), f"{len(tot)} subjects")
# paper: "51.1% displayed anosmia (SST-12 <= 6) compared with only 9.3% of our healthy subjects"
pd_an = (b2.merge(sj, on="Subject").query("group == 'parkinsons_disease'").sst12_correct_0_12 <= 6).mean()
hc_an = (b2.merge(sj, on="Subject").query("group == 'healthy_control'").sst12_correct_0_12 <= 6).mean()
check("anosmia_fraction_pd_51pct", round(pd_an * 100, 1) == 51.1,
      f"PD {pd_an:.3f} (paper 51.1%); HC {hc_an:.3f} (paper 9.3%; the file gives 2/35 = 5.7%: paper HC figure not reproduced)")
check("n_stimuli_12_pens_plus_kit", len(st) == 13, st.Stimulus.tolist())
rng = np.random.default_rng(0)
xi = x.set_index("PD CODE")
spots, good = [], True
for i in rng.choice(len(b1), 8, replace=False):
    r = b1.iloc[int(i)]
    col = st.set_index("Stimulus").loc[r.Stimulus, "source_column"]
    v = xi.loc[r.Subject, col]
    good &= bool(int(v) == int(r.correct))
    spots.append(f"{r.Subject} {r.Stimulus} ({col}): xlsx {v} archive {r.correct}")
check("behavior_1_spot_checks_8", good, spots)
spots, good = [], True
for r in sj.sample(5, random_state=0).itertuples():
    good &= bool(xi.loc[r.Subject, "RMT Dom"] == r.rmt_dominant_source_units)
    spots.append(f"{r.Subject}: RMT Dom xlsx {xi.loc[r.Subject, 'RMT Dom']} archive {r.rmt_dominant_source_units}; total {xi.loc[r.Subject, 'SNIFF TOTAL']}")
check("subjects_spot_checks_5", good, spots)
report = {"archive": "ammann_2025", "n_checks": len(checks), "n_pass": sum(c["pass"] for c in checks), "checks": checks}
(HERE / "qc_report.json").write_text(json.dumps(report, indent=1, ensure_ascii=False, default=str) + "\n")
print(f"{report['n_pass']}/{report['n_checks']} checks pass")
for c in checks:
    if not c["pass"]:
        print("FAIL", c["check"], c["detail"])
