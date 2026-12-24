#!/usr/bin/env python
"""QC for morlein_2016: reconcile with the paper abstract and the raw files; writes qc_report.json."""
import json
import random
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
checks = []


def check(name, ok, detail=""):
    checks.append({"check": name, "pass": bool(ok), "detail": str(detail)})


r = pd.read_csv(HERE / "dtR.csv")
m = pd.read_csv(HERE / "dtM.csv")
b1 = pd.read_csv(HERE / "behavior_1.csv")
b2 = pd.read_csv(HERE / "behavior_2.csv")
st = pd.read_csv(HERE / "stimuli.csv")
mix = pd.read_csv(HERE / "mixtures.csv")
mol = pd.read_csv(HERE / "molecules.csv")

# Abstract (PMID 27180946): "fat samples were collected from 1000+ entire male pig carcasses";
# "Each sample was sniffed by 10 trained assessors, resulting in 11 000+ individual ratings";
# "Pearson correlations ... (panel average) were higher for skatole [r(1029) = 0.59 ...] than for androstenone [r(1029) = 0.44 ...]"
check("n_samples_1031", len(st) == 1031 and len(b2) == 1031, f"{len(st)} (r(1029) implies n = 1031)")
check("n_ratings_11000plus", len(b1) == len(r) == 11380, len(b1))
check("n_assessors_10", b1.Subject.nunique() == 10)
j = b2.set_index("Stimulus").join(mix.pivot(index="Mixture", columns="name", values="concentration_ppm"))
rs, ra = j["mean_deviation_score_0_5"].corr(j["skatole"]), j["mean_deviation_score_0_5"].corr(j["androstenone"])
check("pearson_skatole_0.59", round(rs, 2) == 0.59, f"{rs:.4f}")
check("pearson_androstenone_0.44", round(ra, 2) == 0.44, f"{ra:.4f}")
mean = b1.groupby("Stimulus").deviation_score_0_5.mean()
check("panel_mean_equals_dtM_mdev", ((mean - b2.set_index("Stimulus").mean_deviation_score_0_5).abs() < 0.051).all(), "mdev printed to 1 decimal")
check("score_range_0_5", b1.deviation_score_0_5.between(0, 5).all() and set(b1.deviation_score_0_5.unique()) <= set(range(6)))
check("molecules", sorted(mol.CID) == [6736, 6852393], mol[["CID", "name", "IsomericSMILES"]].to_dict("records"))
rng = random.Random(0)
spots = []
for i in rng.sample(range(len(b1)), 6):
    x = b1.iloc[i]
    raw = r[(r["product"] == x.Stimulus) & (r.rater == x.Subject)].dev.tolist()
    spots.append({"row": x.to_dict(), "raw_scores_for_pair": raw, "ok": raw[int(x.rep) - 1] == x.deviation_score_0_5})
for i in rng.sample(range(len(mix)), 5):
    x = mix.iloc[i]
    col = {"androstenone": "andro", "skatole": "skatol"}[x["name"]]
    v = m.loc[m["product"] == x.Mixture, col].iloc[0]
    spots.append({"row": x.to_dict(), "raw": float(v), "ok": abs(v - x.concentration_ppm) < 1e-12})
check("spot_checks", all(s["ok"] for s in spots), json.dumps(spots, default=str))
obs = {"samples_by_n_ratings": {str(k): int(v) for k, v in b1.groupby("Stimulus").size().value_counts().sort_index().items()},
       "assessor_sample_pairs_rated_twice": int((b1.rep == 2).sum()),
       "samples_with_androstenone_0": int((mix[mix["name"] == "androstenone"].concentration_ppm == 0).sum())}
rep = {"archive": "morlein_2016", "all_pass": all(c["pass"] for c in checks), "checks": checks, "observations": obs}
(HERE / "qc_report.json").write_text(json.dumps(rep, indent=1, sort_keys=True) + "\n")
print({c["check"]: c["pass"] for c in checks}, obs)
