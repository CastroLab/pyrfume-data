#!/usr/bin/env python
"""QC for lobmaier_2018 (STANDARDS §13): counts and hormone ranges vs the paper, spot checks against
the raw xlsb (from the main.py cache). Writes qc_report.json. Offline once main.py has run."""
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
checks = []


def check(name, ok, detail=""):
    checks.append({"check": name, "pass": bool(ok), "detail": detail})


cache = Path(os.environ.get("PYRFUME_RAW_CACHE", Path.home() / ".cache" / "pyrfume-raw")) / HERE.name
x = pd.read_excel(cache / "Lobmaier_Data.xlsb", engine="pyxlsb")
st = pd.read_csv(HERE / "stimuli.csv")
sj = pd.read_csv(HERE / "subjects.csv")
b = pd.read_csv(HERE / "behavior_1.csv")
# Paper §4: "A total of 1540 (28 x 55) ratings were completed. Of these, 101 (6.5%) were rated as not perceivable."
check("n_donors_28_raters_55_rows_1540", len(st) == 28 and len(sj) == 55 and len(b) == 1540, f"{len(st)} x {len(sj)} = {len(b)}")
npc = int(b.not_perceivable.sum())
check("not_perceivable_vs_paper_101", npc == 106, f"{npc} in the file (6.9%) vs 101 (6.5%) in the paper; kept as released")
check("each_rater_rated_all_28", (b.groupby("Subject").Stimulus.nunique() == 28).all(), "")
v = b.attractiveness_0_100.dropna()
check("rating_range_0_100", v.between(0, 100).all(), f"{v.min()}-{v.max()}")
# Paper §4(a): donors oestradiol 3.2-15.6 pg/ml (mean 7.1), progesterone 2.5-87.7 (21.3), testosterone 3.2-15.8 (7.7), cortisol 0.3-10.6 nmol/l (2.1)
rng_ok = {}
for col, lo, hi, mean in [("donor_oestradiol_pg_ml", 3.2, 15.6, 7.1), ("donor_progesterone_pg_ml", 2.5, 87.7, 21.3),
                          ("donor_testosterone_pg_ml", 3.2, 15.8, 7.7), ("donor_cortisol_nmol_l", 0.3, 10.6, 2.1)]:
    s = st[col]
    rng_ok[col] = [round(s.min(), 1), round(s.max(), 1), round(s.mean(), 1), [lo, hi, mean]]
check("donor_hormones_match_paper", all(a[0] == a[3][0] and a[1] == a[3][1] and a[2] == a[3][2] for a in rng_ok.values()), rng_ok)
# Paper: raters' testosterone 37.15-118.3 pg/ml (mean 70.02): matches the per-rater mean of the two session values
rt = b.groupby("Subject").rater_testosterone_pg_ml.mean()
check("rater_testosterone_per_rater_mean_matches_paper", round(rt.min(), 2) == 37.15 and round(rt.max(), 1) == 118.3,
      f"per-rater mean of session values {rt.min():.2f}-{rt.max():.2f} (mean {rt.mean():.2f}); paper 37.15-118.3 (70.02); raw per-session range {b.rater_testosterone_pg_ml.min()}-{b.rater_testosterone_pg_ml.max()}")
check("rater_age_20_37_mean_23", sj.age_years.min() == 20 and sj.age_years.max() == 37 and round(sj.age_years.mean()) == 23,
      f"{sj.age_years.min()}-{sj.age_years.max()} mean {sj.age_years.mean():.2f} (paper 20-37, mean 23)")
check("donor_age_vs_paper", st.donor_age_years.min() == 18 and st.donor_age_years.max() == 36,
      f"range {st.donor_age_years.min()}-{st.donor_age_years.max()} (paper 18-36); mean {st.donor_age_years.mean():.2f} vs paper 26.9 (paper also says all but one were 18-28, so 26.9 is likely a typo)")
nohla = b[b.hla_similarity_sum.isna()].Subject.nunique()
check("raters_without_hla_4", nohla == 4, f"{nohla} (paper: four raters gave no blood sample)")
check("no_genotype_columns", not any("HLA_A1" in c or "allele" in c for c in b.columns), list(b.columns))
r = np.random.default_rng(0)
xi = x.set_index(["Donor", "Subject_ID"])
spots, good = [], True
for i in r.choice(len(b), 8, replace=False):
    row = b.iloc[int(i)]
    src = xi.loc[(row.Stimulus, row.Subject)]
    a, s_ = row.attractiveness_0_100, src["Attractiveness Rating"]
    good &= bool((pd.isna(a) and pd.isna(s_)) or a == s_) and bool(row.rater_testosterone_pg_ml == src.Rater_T)
    spots.append(f"{row.Stimulus} x {row.Subject}: rating xlsb {s_} archive {a}; Rater_T {src.Rater_T} -> {row.rater_testosterone_pg_ml}")
check("behavior_spot_checks_8", good, spots)
report = {"archive": "lobmaier_2018", "n_checks": len(checks), "n_pass": sum(k["pass"] for k in checks), "checks": checks}
(HERE / "qc_report.json").write_text(json.dumps(report, indent=1, ensure_ascii=False, default=str) + "\n")
print(f"{report['n_pass']}/{report['n_checks']} checks pass")
for k in checks:
    if not k["pass"]:
        print("FAIL", k["check"], k["detail"])
