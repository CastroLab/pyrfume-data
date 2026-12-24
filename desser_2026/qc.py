#!/usr/bin/env python
"""QC for desser_2026 (STANDARDS §13): counts vs the release README, rating summaries reproduced from
behavior_1 against the authors' ratings_by_odor.csv and association_counts.csv, connectivity spot
checks. Writes qc_report.json. Offline."""
import io
import json
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
checks = []


def check(name, ok, detail=""):
    checks.append({"check": name, "pass": bool(ok), "detail": detail})


R = "odor_connectivity_R1/"
with zipfile.ZipFile(HERE / "odor_connectivity_R1.zip") as z:
    by_odor = pd.read_csv(io.BytesIO(z.read(R + "revision/ratings/ratings_by_odor.csv")))
    assoc = pd.read_csv(io.BytesIO(z.read(R + "revision/ratings/association_counts.csv")))
    mz = pd.read_csv(io.BytesIO(z.read(R + "connectivity_matrices/mean_Z_caramel.csv")), index_col=0)
st = pd.read_csv(HERE / "stimuli.csv")
sj = pd.read_csv(HERE / "subjects.csv")
b = pd.read_csv(HERE / "behavior_1.csv", float_precision="round_trip")
p = pd.read_csv(HERE / "physiology_1.csv", float_precision="round_trip")
# README: "Two cohorts: 2023 (n=47, female) and 2025 (n=40, mixed)"; summary_rerun: 2025 = 20 M / 20 F
g = sj.groupby(["cohort", "sex"]).size().to_dict()
check("subjects_47F_and_20M20F", len(sj) == 87 and g == {("cohort_1_2023", "female"): 47, ("cohort_2_2025", "female"): 20, ("cohort_2_2025", "male"): 20}, {str(k): v for k, v in g.items()})
check("behavior_rows_47x6_plus_40x4", len(b) == 47 * 6 + 40 * 4, len(b))
check("physiology_rows_6x780", len(p) == 6 * 780, len(p))
m = b.merge(sj, on="Subject")
m["cohort_year"] = m.cohort.str[-4:].astype(int)
bad = []
for r in by_odor.itertuples():
    col = {"pleasantness": "pleasantness_neg5_pos5", "intensity": "intensity_0_10", "edibility": "edibility_0_10"}[r.measure]
    v = m[(m.Stimulus == r.odor) & (m.cohort_year == r.cohort)][col].dropna()
    if len(v) != r.n or round(v.mean(), 4) != round(r.mean, 4) or round(v.std(ddof=1), 4) != round(r.sd, 4):
        bad.append(f"{r.odor} {r.cohort} {r.measure}: archive n={len(v)} mean={v.mean():.4f} vs {r.n} {r.mean}")
check("ratings_by_odor_reproduced", not bad, bad or f"all {len(by_odor)} odor x cohort x measure rows: n, mean, sd match")
bad = []
for r in assoc.itertuples():
    v = m[(m.Stimulus == r.odor) & (m.cohort_year == r.cohort)].taste_association.value_counts()
    for k in ["sweet", "sour", "bitter", "salty"]:
        if int(v.get(k, 0)) != getattr(r, k):
            bad.append(f"{r.odor} {r.cohort} {k}: {int(v.get(k, 0))} vs {getattr(r, k)}")
    if int(v.get("none", 0)) != r.no_taste_association:
        bad.append(f"{r.odor} {r.cohort} none: {int(v.get('none', 0))} vs {r.no_taste_association}")
check("association_counts_reproduced", not bad, bad or f"all {len(assoc)} odor x cohort rows match")
check("value_ranges", b.pleasantness_neg5_pos5.dropna().between(-5, 5).all() and b.intensity_0_10.dropna().between(0, 10).all(),
      f"pleasantness {b.pleasantness_neg5_pos5.min()}..{b.pleasantness_neg5_pos5.max()}, intensity {b.intensity_0_10.min()}..{b.intensity_0_10.max()}, edibility {b.edibility_0_10.min()}..{b.edibility_0_10.max()}")
rng = np.random.default_rng(0)
pc = p[p.Stimulus == "caramel"].reset_index(drop=True)
spots, good = [], True
for i in rng.choice(len(pc), 6, replace=False):
    r = pc.iloc[int(i)]
    good &= bool(np.isclose(mz.loc[r.roi_a, r.roi_b], r.mean_fisher_z) and np.isclose(mz.loc[r.roi_b, r.roi_a], r.mean_fisher_z))
    spots.append(f"caramel {r.roi_a}-{r.roi_b}: matrix {mz.loc[r.roi_a, r.roi_b]} archive {r.mean_fisher_z}")
check("physiology_spot_checks_6", good, spots)
report = {"archive": "desser_2026", "n_checks": len(checks), "n_pass": sum(k["pass"] for k in checks), "checks": checks}
(HERE / "qc_report.json").write_text(json.dumps(report, indent=1, ensure_ascii=False, default=str) + "\n")
print(f"{report['n_pass']}/{report['n_checks']} checks pass")
for k in checks:
    if not k["pass"]:
        print("FAIL", k["check"], k["detail"])
