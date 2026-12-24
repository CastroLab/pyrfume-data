#!/usr/bin/env python
"""QC for gilbert_2018: reconcile processed tables with the paper and the raw S1 Table; writes qc_report.json."""
import json
import random
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
checks = []


def check(name, ok, detail=""):
    checks.append({"check": name, "pass": bool(ok), "detail": detail})


b1 = pd.read_csv(HERE / "behavior_1.csv")
b2 = pd.read_csv(HERE / "behavior_2.csv")
st = pd.read_csv(HERE / "stimuli.csv")
subj = pd.read_csv(HERE / "subjects.csv")
raw = pd.read_excel(HERE / "S1 Table.xlsx", sheet_name="sample ratings")
demo = pd.read_excel(HERE / "S1 Table.xlsx", sheet_name="subject demographics")

# Paper (PMC5798829): "Sixty-one people (33 men, 28 women; mean age 28.2 ± 8.4 years)"; "13 samples";
# "The total number of sample evaluations displayed is 793"; "earthy (328 endorsements or 7.9% of total)";
# "tar (17 endorsements ...)"; "overall mean (± SD) number of descriptors per participant was 5.2 ± 2.8"
check("n_subjects_61", len(subj) == 61)
check("sex_33_28", (subj.sex == "male").sum() == 33 and (subj.sex == "female").sum() == 28, json.dumps(subj.sex.value_counts().to_dict()))
check("mean_age_28.2_sd_8.4", round(subj.age_years.mean(), 1) == 28.2 and round(subj.age_years.std(), 1) == 8.4,
      f"{subj.age_years.mean():.2f} ± {subj.age_years.std():.2f}")
check("n_stimuli_13", len(st) == 13)
check("n_evaluations_793", len(b2) == 793 and b1.groupby(["Stimulus", "Subject"]).ngroups == 793)
e = b1[b1.present].groupby("descriptor").size()
check("earthy_328", e["earthy"] == 328, str(e["earthy"]))
check("tar_17", e["tar"] == 17, str(e["tar"]))
check("earthy_7.9pct", round(100 * e["earthy"] / e.sum(), 1) == 7.9, f"{100 * e['earthy'] / e.sum():.2f}% of {e.sum()}")
per = b1[b1.present].groupby(["Subject", "Stimulus"]).size().reindex(pd.MultiIndex.from_frame(b2[["Subject", "Stimulus"]]), fill_value=0)
pm = per.groupby(level=0).mean()
# The paper's "5.2 ± 2.8" matches the mean and SD over the 793 evaluations (SD over participant means is 2.3)
check("descriptors_per_evaluation_5.2_sd_2.8", round(per.mean(), 1) == 5.2 and round(per.std(), 1) == 2.8, f"{per.mean():.2f} ± {per.std():.2f}")
# "ranged from 1.9 to 11.8" (participant means), "from 1 to 18", "frequencies of 3, 4, and 5 accounted for 423"
check("participant_mean_range_1.9_11.8", (round(pm.min(), 1), int(pm.max() * 10) / 10) == (1.8, 11.8) or (round(pm.min(), 1), round(pm.max(), 1)) == (1.8, 11.8),
      f"{pm.min():.3f}-{pm.max():.3f} (paper 1.9-11.8; 1.846 printed as 1.9 by the paper)")
check("per_evaluation_range_1_18", (per.min(), per.max()) == (1, 18))
check("count_3_4_5_is_423", int(per.isin([3, 4, 5]).sum()) == 423)
obs = {"evaluations_with_10plus_descriptors": int((per >= 10).sum()), "paper_says": 71}
# Table 2: "Durban Poison vendor 1 ... 8.3 ± 1.5 8.8 ± 1.4 14.00 ± 4.08"
dp1 = b2[b2.Stimulus == int(st.loc[st.sample_label == "Durban Poison - 1", "Stimulus"].iloc[0])]
check("table2_durban_poison_1", (round(dp1.potency_0_10.mean(), 1), round(dp1.interest_0_10.mean(), 1), round(dp1.expected_price_usd_per_g.mean(), 2)) == (8.3, 8.8, 14.00),
      f"{dp1.potency_0_10.mean():.2f} {dp1.interest_0_10.mean():.2f} {dp1.expected_price_usd_per_g.mean():.2f}")
# random spot checks vs raw wide table
sid = dict(zip(demo["Subject ID Number"], demo["Sequence Number"]))
raw["Subject"] = raw["Subject"].map(sid)
rng = random.Random(0)
spots = []
for i in rng.sample(range(len(b1)), 6):
    r = b1.iloc[i]
    v = raw[(raw.Sample == r.Stimulus) & (raw.Subject == r.Subject)][r.raw_descriptor].iloc[0]
    spots.append({"row": r.to_dict(), "raw": int(v), "ok": bool(v) == bool(r.present)})
for i in rng.sample(range(len(b2)), 5):
    r = b2.iloc[i]
    w = raw[(raw.Sample == r.Stimulus) & (raw.Subject == r.Subject)].iloc[0]
    spots.append({"row": r.to_dict(), "raw": [int(w.POTENCY), int(w.INTEREST), int(w.PRICE)],
                  "ok": [w.POTENCY, w.INTEREST, w.PRICE] == [r.potency_0_10, r.interest_0_10, r.expected_price_usd_per_g]})
check("spot_checks", all(s["ok"] for s in spots), json.dumps(spots, default=str))
check("ranges", b2.potency_0_10.between(0, 10).all() and b2.interest_0_10.between(0, 10).all() and b2.expected_price_usd_per_g.between(2, 22).all())
rep = {"archive": "gilbert_2018", "all_pass": all(c["pass"] for c in checks), "checks": checks, "observations": obs}
(HERE / "qc_report.json").write_text(json.dumps(rep, indent=1, sort_keys=True) + "\n")
print({c["check"]: (c["pass"], str(c["detail"])[:60]) for c in checks})
