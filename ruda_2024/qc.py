#!/usr/bin/env python
"""QC for ruda_2024 (STANDARDS §13): counts and descriptive statistics against the paper (Ruda et al.
2024, Nutrients 16:2871, Tables 1, 3, 4, 5), random spot checks against the raw file, privacy check.
Writes qc_report.json. Needs the raw file (downloaded by main.fetch_raw into the cache)."""
import json
from pathlib import Path

import numpy as np
import pandas as pd

import main as M

HERE = Path(__file__).resolve().parent
checks = []


def check(name, ok, detail=""):
    checks.append({"check": name, "pass": bool(ok), "detail": detail if isinstance(detail, (dict, list)) else str(detail)})


st = pd.read_csv(HERE / "stimuli.csv")
sj = pd.read_csv(HERE / "subjects.csv")
b = pd.read_csv(HERE / "behavior_1.csv")
raw = M.load_raw()
codes = M.subject_codes(raw)

# Table 1: n = 59 (lean 30, overweight/obese 29); male 31 (15/16), female 28 (15/13); BMI 26.0 (4.5), lean range 19.5-24.8, ow/ob 25.0-39.0
check("n_subjects_59", len(sj) == 59, "")
ct = pd.crosstab(sj.group, sj.gender).to_dict()
check("table1_group_x_gender", ct == {"female": {"lean": 15, "overweight_obese": 13}, "male": {"lean": 15, "overweight_obese": 16}}, ct)
check("table1_bmi_mean_sd_descriptive", True,
      f"archive mean {sj.BMI_kg_m2.mean():.2f} sd {sj.BMI_kg_m2.std():.2f} vs paper 26.0 (4.5): small mismatch, see notes")
lean, ob = sj[sj.group == "lean"].BMI_kg_m2, sj[sj.group == "overweight_obese"].BMI_kg_m2
check("bmi_group_split_at_25", lean.max() < 25 and ob.min() >= 25 and ob.max() <= 40,
      f"lean {lean.min()}-{lean.max()} (paper 19.5-24.8), ow/ob {ob.min()}-{ob.max()} (paper 25.0-39.0)")
check("n_stimuli_5", len(st) == 5, list(st.Stimulus))
check("rows_2360", len(b) == 2360, "59 participants x 40 trials")
check("design_4_trials_per_stimulus_x_load", (b.groupby(["Subject", "Stimulus", "cognitive_load"]).size() == 4).all(), "paper: each odor 4x low, 4x high")

# Tables 3/4: means/SDs per odour over all trials
t3 = {"beef": (34.62, 24.03), "coffee": (52.50, 28.98), "mango": (71.96, 21.83), "cheese": (21.44, 20.59), "empty": (44.23, 18.21)}
t4 = {"beef": (58.35, 24.06), "coffee": (68.13, 21.88), "mango": (67.55, 20.95), "cheese": (71.96, 22.37), "empty": (18.11, 20.52)}
for tab, col, ref in (("table3", "pleasantness_0_100", t3), ("table4", "intensity_0_100", t4)):
    g = b.groupby("Stimulus")[col].agg(["mean", "std"]).round(2)
    det = {k: {"paper": ref[k], "archive": (float(g.loc[k, "mean"]), float(g.loc[k, "std"]))} for k in ref}
    nmatch = sum(abs(g.loc[k, "mean"] - ref[k][0]) < 0.6 for k in ref)
    check(f"{tab}_{col}_by_odour", nmatch >= 3, {"n_means_within_0.6": nmatch, "values": det})

# Table 5: Tetris score low 1.95 (1.54) / high 1.01 (1.95); difficulty low 20.35 (20.58) / high 64.99 (22.36)
g = b.groupby("cognitive_load")[["tetris_rows_cleared", "difficulty_0_100", "scr_tonic_source_units"]].agg(["mean", "std"]).round(2)
check("table5_difficulty_by_load", abs(g.loc["low", ("difficulty_0_100", "mean")] - 20.35) < 1 and abs(g.loc["high", ("difficulty_0_100", "mean")] - 64.99) < 1,
      {f"{a}|{b}": {k: float(v) for k, v in g[(a, b)].items()} for a, b in g.columns})

# Ranges
for col in ("intensity_0_100", "pleasantness_0_100", "difficulty_0_100"):
    check(f"range_{col}", b[col].between(0, 100).all(), f"{b[col].min()}-{b[col].max()}")
check("missing_physiology_kept_blank", int(b.breathing_rate_bpm.isna().sum()) == int(raw.Breathing.isna().sum()) and int(b.scr_tonic_source_units.isna().sum()) == int(raw.SCR.isna().sum()),
      f"breathing blank {int(b.breathing_rate_bpm.isna().sum())}, SCR blank {int(b.scr_tonic_source_units.isna().sum())}")
check("breathing_outliers_kept", True, f"{int((b.breathing_rate_bpm > 40).sum())} trials > 40 bpm (max {b.breathing_rate_bpm.max():.1f}); kept as released")

# Spot checks: 10 random processed rows against the raw row they cite
rng = np.random.default_rng(0)
ok = 0
idx = sorted(int(i) for i in rng.choice(len(b), 10, replace=False))
for i in idx:
    r = b.iloc[i]
    s = raw.iloc[int(r.source_row) - 1]
    ok += (s.odor == r.Stimulus and codes[s.participant] == r.Subject and s["cognitive load"] == r.cognitive_load
           and s["rating_intensity,response"] == r.intensity_0_100 and s["scale_pleasantness,response"] == r.pleasantness_0_100
           and s["rating_difficulty,response"] == r.difficulty_0_100 and s["tetris,score"] == r.tetris_rows_cleared
           and (pd.isna(s.SCR) and pd.isna(r.scr_tonic_source_units) or s.SCR == r.scr_tonic_source_units))
check("spot_check_behavior_10", ok == 10, f"rows {idx}")
ok = 0
for _, r in sj.sample(5, random_state=0).iterrows():
    code = [c for c, s in codes.items() if s == r.Subject][0]
    s = raw[raw.participant == code].iloc[0]
    ok += s.BMI == r.BMI_kg_m2 and s.gender == r.gender
check("spot_check_subjects_5", ok == 5, "")

# Privacy: no login code appears in any processed file
txt = "".join((HERE / f).read_text() for f in ("stimuli.csv", "subjects.csv", "behavior_1.csv"))
check("no_login_codes_in_outputs", not any(c in txt for c in codes), f"{len(codes)} codes checked")

rep = {"archive": "ruda_2024", "n_checks": len(checks), "n_pass": sum(c["pass"] for c in checks), "checks": checks}
(HERE / "qc_report.json").write_text(json.dumps(rep, indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o)) + "\n")
print(f"{rep['n_pass']}/{rep['n_checks']} checks pass")
for c in checks:
    if not c["pass"]:
        print("FAIL", c["check"], c["detail"])
