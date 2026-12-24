#!/usr/bin/env python
"""QC for ernstgard_2017: reconcile with the paper (PMC5614536) and the raw S1 File; writes qc_report.json."""
import json
import random
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
checks, obs = [], {}


def check(name, ok, detail=""):
    checks.append({"check": name, "pass": bool(ok), "detail": str(detail)})


b1 = pd.read_csv(HERE / "behavior_1.csv")
b2 = pd.read_csv(HERE / "behavior_2.csv")
mol = pd.read_csv(HERE / "molecules.csv")
ot = pd.read_excel(HERE / "pone.0185479.s001.xlsx", sheet_name="OT data", header=1)
med = b1.groupby(["Stimulus", "threshold_type", "method"]).threshold_ppb.median()
cnt = b1.groupby(["Stimulus", "threshold_type", "method"]).size()
# Paper: "The median odor thresholds of acrolein, crotonaldehyde and hexanal were 17, 0.8, and 97 ppb"
check("median_OT_acrolein_17", round(med["acrolein", "odor_detection", "olfactometer_bag"]) == 17, med["acrolein", "odor_detection", "olfactometer_bag"])
check("median_OT_crotonaldehyde_0.8", med["crotonaldehyde", "odor_detection", "olfactometer_bag"] == 0.8)
check("median_OT_hexanal_97", round(med["hexanal", "odor_detection", "olfactometer_bag"]) == 97, med["hexanal", "odor_detection", "olfactometer_bag"])
# "Two of 18 subjects did not detect any odor [acrolein]"; crotonaldehyde: "two subjects did not perceive" of 20
check("acrolein_OT_16_of_18", cnt["acrolein", "odor_detection", "olfactometer_bag"] == 16)
check("crotonaldehyde_OT_18_of_20", cnt["crotonaldehyde", "odor_detection", "olfactometer_bag"] == 18)
# "Eleven of 20 subjects detected the odor of crotonaldehyde already at the lowest concentration ... 0.8 ppb"
check("crotonaldehyde_11_at_0.8", (b1[(b1.Stimulus == "crotonaldehyde") & (b1.threshold_type == "odor_detection")].threshold_ppb == 0.8).sum() == 11)
# "whereas the medians [LT] were 3 and 390 ppb for the latter two"
check("median_LT_crotonaldehyde_3", round(med["crotonaldehyde", "lateralization", "olfactometer_bag"]) == 3, med["crotonaldehyde", "lateralization", "olfactometer_bag"])
check("amber_bottle_n_10", cnt["hexanal", "odor_detection", "amber_bottle"] == 10, "'Ten of the previous subjects were tested' with amber bottles")
check("molecules", mol.set_index("CID")["name"].to_dict() == {6184: "hexanal", 7847: "acrolein", 447466: "crotonaldehyde"}, mol.to_dict("records"))
check("confidence_range", b2.confidence_pct_50_100.between(50, 100).all() and len(b2) == 365)
rng = random.Random(0)
spots = []
colmap = {("acrolein", "olfactometer_bag"): "Acrolein, ppb", ("crotonaldehyde", "olfactometer_bag"): "Crotonaldehyde, ppb",
          ("hexanal", "olfactometer_bag"): "Hexanal, bag, ppb", ("hexanal", "amber_bottle"): "Hexanal, bottle, ppb"}
otb = b1[b1.threshold_type == "odor_detection"]
for i in rng.sample(range(len(otb)), 5):
    r = otb.iloc[i]
    v = ot.loc[ot.Subject == r.Subject, colmap[(r.Stimulus, r.method)]].iloc[0]
    spots.append({"row": r.to_dict(), "raw": float(v), "ok": v == r.threshold_ppb})
check("spot_checks_behavior_1", all(s["ok"] for s in spots), json.dumps(spots, default=str))
cr = pd.read_excel(HERE / "pone.0185479.s001.xlsx", sheet_name="Confidence rating data", header=1).iloc[:, 1:]
spots = []
for i in rng.sample(range(len(b2)), 5):
    r = b2.iloc[i]
    w = cr.iloc[int(r.source_row) - 1]
    spots.append({"row": r.to_dict(), "raw": w.tolist(), "ok": [int(w.iloc[0]), int(w.iloc[2]), bool(w.iloc[3])] == [r.Subject, r.confidence_pct_50_100, r.correct]})
check("spot_checks_behavior_2", all(s["ok"] for s in spots), json.dumps(spots, default=str))
# Source-vs-text discrepancies, kept as released
obs["acrolein_LT_values"] = int(cnt.get(("acrolein", "lateralization", "olfactometer_bag"), 0))
obs["acrolein_LT_note"] = "paper text: 'No lateralization threshold could be identified for acrolein'; S1 File has one acrolein LT (subject 1, 10.866 ppb)"
obs["hexanal_LT_median_ppb"] = float(med["hexanal", "lateralization", "olfactometer_bag"])
obs["hexanal_LT_note"] = "paper text gives median 390 ppb; S1 File's 8 values give 487.2"
obs["hexanal_OT_range_ppb"] = [float(otb[(otb.Stimulus == "hexanal") & (otb.method == "olfactometer_bag")].threshold_ppb.min()), float(otb[(otb.Stimulus == "hexanal") & (otb.method == "olfactometer_bag")].threshold_ppb.max())]
obs["hexanal_OT_range_note"] = "paper text: 'individual values ranging ... (11.7-3911 ppb)'; S1 File uses a different set of concentration values (probably nominal vs measured)"
rep = {"archive": "ernstgard_2017", "all_pass": all(c["pass"] for c in checks), "checks": checks, "observations": obs}
(HERE / "qc_report.json").write_text(json.dumps(rep, indent=1, sort_keys=True) + "\n")
print({c["check"]: c["pass"] for c in checks})
