#!/usr/bin/env python
"""QC for yao_2020: participant counts/demographics vs the paper (PMC7661314), spot checks vs raw; writes qc_report.json."""
import json
import random
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
checks = []


def check(name, ok, detail=""):
    checks.append({"check": name, "pass": bool(ok), "detail": str(detail)})


b1 = pd.read_csv(HERE / "behavior_1.csv")
b2 = pd.read_csv(HERE / "behavior_2.csv")
subj = pd.read_csv(HERE / "subjects.csv")
raw = pd.read_excel(HERE / "rspb20201772_si_002.xlsx", sheet_name=None)
# Paper Methods: "36 (17 males, mean age ± s.d. = 22.1 ± 2.3 years) in Experiment 1, 36 (17 males, 21.9 ± 2.7 years) in
# Experiment 2, 36 (18 males, 21.7 ± 2.6 years) in Experiment 3 and 36 (18 males, 21.2 ± 2.3 years) in Experiment 4"
PAPER = {1: (36, 17, 22.1, 2.3), 2: (36, 17, 21.9, 2.7), 3: (36, 18, 21.7, 2.6), 4: (36, 18, 21.2, 2.3)}
for e, (n, males, m, sd) in PAPER.items():
    s = subj[subj.experiment == e]
    got = (len(s), int((s.sex == "male").sum()), float(round(s.age_years.mean(), 1)), float(round(s.age_years.std(), 1)))
    check(f"exp{e}_n_males_age", got == (n, males, m, sd), f"archive {got} vs paper {(n, males, m, sd)}")
check("n_rows_behavior_1", len(b1) == 3 * 36 * 3 * 2 + 36 * 3 * 4, len(b1))
check("n_rows_behavior_2", len(b2) == 36 * 4, len(b2))
check("no_missing", b1.notna().all().all() and b2.notna().all().all())
check("ranges", b1.intensity_0_100.between(0, 100).all() and b1.sniff_vigor_1_10.between(1, 10).all())
inv = {"normal_sniffing": "norm", "other_nostril_closed_mouth_open": "otr.nos.clsd", "air_blown_into_other_nostril": "otr.nos.add.air",
       "air_blown_onto_contralateral_hand": "cl.hand.add.air", "before_saline": "pre.SAL", "after_saline": "post.SAL",
       "before_tetracaine": "pre.TTC", "after_tetracaine": "post.TTC"}
meas = {"intensity_0_100": "int", "odor_flow_rate": "flow", "nasal_pressure": "press", "sniff_vigor_1_10": "vigor"}
rng = random.Random(0)
spots = []
for i in rng.sample(range(len(b1)), 6):
    r = b1.iloc[i]
    df = raw[f"Exp. {r.experiment}"]
    row = df[df["subject.ID"] == r.Subject.split("_")[1]].iloc[0]
    ok = all(abs(float(row[f"{r.Stimulus}.{inv[r.condition]}.{m}"]) - r[c]) < 1e-9 for c, m in meas.items())
    spots.append({"row": r.to_dict(), "ok": ok})
for i in rng.sample(range(len(b2)), 5):
    r = b2.iloc[i]
    row = raw["Exp. 4"][raw["Exp. 4"]["subject.ID"] == r.Subject.split("_")[1]].iloc[0]
    c = inv[r.condition]
    ok = abs(row[f"NPR.a.{c}"] - r.npr_actual) < 1e-9 and abs(row[f"NPR.p.{c}"] - r.npr_perceived) < 1e-9
    spots.append({"row": r.to_dict(), "ok": bool(ok)})
check("spot_checks", all(s["ok"] for s in spots), json.dumps(spots, default=str))
rep = {"archive": "yao_2020", "all_pass": all(c["pass"] for c in checks), "checks": checks}
(HERE / "qc_report.json").write_text(json.dumps(rep, indent=1, sort_keys=True) + "\n")
print({c["check"]: (c["pass"], c["detail"][:70]) for c in checks})
