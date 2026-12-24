#!/usr/bin/env python
"""QC for li_2024: reconcile processed tables with the raw files; writes qc_report.json."""
import json
import random
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
checks = []


def check(name, ok, detail=""):
    checks.append({"check": name, "pass": bool(ok), "detail": detail})


raw = {n: pd.read_csv(HERE / f"{n}_cut.csv", index_col=0) for n in ("Ottawa", "PROBE", "DeNoPa")}
b1 = pd.read_csv(HERE / "behavior_1.csv")
b2 = pd.read_csv(HERE / "behavior_2.csv")
subj = pd.read_csv(HERE / "subjects.csv")
st = pd.read_csv(HERE / "stimuli.csv")

check("n_subjects", len(subj) == 194 + 209 + 247, f"{len(subj)} (Ottawa 194 + PROBE 209 + DeNoPa 247)")
exp_b1 = 194 * 40 + 209 * 40 + (668 - 15) * 16
check("n_behavior_1_rows", len(b1) == exp_b1, f"{len(b1)} vs expected {exp_b1}")
dx = subj.diagnosis.value_counts().to_dict()
# Preprint abstract (Europe PMC PPR892526): "301 patients with PD or DLB ... 36 ... MSA, 32 ... PSP and 281 ... healthy controls" (n=650)
check("paper_counts", (dx.get("PD", 0) + dx.get("DLB", 0), dx.get("MSA", 0), dx.get("PSP", 0), dx.get("HC", 0)) == (301, 36, 32, 281), json.dumps(dx))
check("n_stimuli", len(st) == 60, str(len(st)))
# item sums equal the released total scores
for n, df in raw.items():
    tot = "UPSIT" if "UPSIT" in df else "SST.ID"
    sub = b1[b1.Subject.str.startswith(n + "_")]
    s = sub.groupby(["Subject", "visit"]).correct.sum()
    rel = b2[(b2.Stimulus == ("UPSIT_total" if tot == "UPSIT" else "SST_ID_total")) & b2.Subject.str.startswith(n + "_")].set_index(["Subject", "visit"]).score
    j = pd.concat([s, rel], axis=1, join="inner").dropna()
    check(f"item_sum_equals_total_{n}", (j.iloc[:, 0] == j.iloc[:, 1]).all(), f"{len(j)} visits compared")
# random spot checks against raw cells
rng = random.Random(0)
vmap = {"baseline": ["BL", "baseline"], "followup_48_months": ["48FU"], "followup_72_months": ["72FU"]}
spots = []
for i in rng.sample(range(len(b1)), 8):
    r = b1.iloc[i]
    test, num = r.Stimulus.rsplit("_", 1)
    df = raw[r.Subject.split("_")[0]]
    col = ("UPSIT." if test == "UPSIT" else "SS.ID.") + num
    row = df[(df.ID == r.Subject) & df.EVENT_ID.isin(vmap[r.visit])].iloc[0]
    ok = bool(row[col + ".B"]) == bool(r.correct)
    if col + ".M" in df:
        ok &= (pd.isna(row[col + ".M"]) and pd.isna(r.selected_option)) or row[col + ".M"] == r.selected_option
    spots.append({"row": r.to_dict(), "raw_B": int(row[col + ".B"]), "ok": bool(ok)})
check("spot_check_behavior_1", all(s["ok"] for s in spots), json.dumps(spots, default=str))
spots = []
cmap = {"UPSIT_total": "UPSIT", "SST_ID_total": "SST.ID", "SST_TH": "SST.TH", "SST_DS": "SST.DS"}
for i in rng.sample(range(len(b2)), 6):
    r = b2.iloc[i]
    df = raw[r.Subject.split("_")[0]]
    row = df[(df.ID == r.Subject) & df.EVENT_ID.isin(vmap[r.visit])].iloc[0]
    v = row[cmap[r.Stimulus]]
    ok = (pd.isna(v) and pd.isna(r.score)) or v == r.score
    spots.append({"row": r.to_dict(), "raw": None if pd.isna(v) else float(v), "ok": bool(ok)})
check("spot_check_behavior_2", all(s["ok"] for s in spots), json.dumps(spots, default=str))
check("ranges", b2[b2.Stimulus == "UPSIT_total"].score.between(0, 40).all() and b2[b2.Stimulus == "SST_ID_total"].score.dropna().between(0, 16).all()
      and b2[b2.Stimulus.isin(["SST_TH", "SST_DS"])].score.between(0, 16).all(), "scores within test ranges")
# source quirks (observations, not failures)
obs = {
    "ottawa_selected_option_5": int((b1.Subject.str.startswith("Ottawa_") & (b1.selected_option == 5)).sum()),
    "denopa_selected_option_0": int((b1.Subject.str.startswith("DeNoPa_") & (b1.selected_option == 0)).sum()),
    "group_counts": subj.groupby(["cohort", "diagnosis_group"]).size().to_dict(),
}
obs["group_counts"] = {f"{k[0]}|{k[1]}": v for k, v in obs["group_counts"].items()}
rep = {"archive": "li_2024", "all_pass": all(c["pass"] for c in checks), "checks": checks, "observations": obs}
(HERE / "qc_report.json").write_text(json.dumps(rep, indent=1, sort_keys=True) + "\n")
print(json.dumps({c["check"]: c["pass"] for c in checks}), obs)
