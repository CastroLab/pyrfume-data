#!/usr/bin/env python
"""QC for kehl_2024: reconcile processed tables with the paper and the raw files.

Writes qc_report.json. Run after main.py. Offline, deterministic (fixed RNG seed).
"""
import json
import re
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.io as sio

HERE = Path(__file__).resolve().parent
checks = []


def check(name, expected, observed, ok=None, note=""):
    ok = (expected == observed) if ok is None else bool(ok)
    checks.append({"check": name, "expected": expected, "observed": observed, "pass": ok, "note": note})


st = pd.read_csv(HERE / "stimuli.csv")
sb = pd.read_csv(HERE / "subjects.csv")
be = pd.read_csv(HERE / "behavior_1.csv")
ph = pd.read_csv(HERE / "physiology_1.csv")

# Paper: "15 odours (+1 odourless control) were presented 8 times"
check("n_stimuli (15 odours + 1 control)", 16, len(st))
# Names in odor_names.mat (MATLAB string object, UTF-16 in the function workspace) equal Fig-4-e names
fw = sio.loadmat(HERE / "odor_names.mat")["__function_workspace__"].tobytes().decode("latin1")
utf16 = "".join(re.findall(r"(?:[A-Za-z ]\x00){3,}", fw)).replace("\x00", "")
# Known spelling difference between the two source files: 'Liquorice' (Fig-4-e) vs 'licorice' (odor_names.mat)
check("odor_names.mat names (concatenated) == stimuli.name in order (liquorice/licorice spelling)",
      "".join(st["name"]).replace("liquorice", "licorice"), utf16)
# Paper: "17 patients", "27 sessions"
check("n_participants", 17, int((sb.subject_type == "participant").sum()))
check("n_sessions in behavior", 27, int(be.session.nunique()))
# Paper: "A total of 2,416 units ... 622 amygdala, 464 EC, 634 hippocampus, 419 PHC and 277 PC"
units = sb[sb.subject_type == "unit"]
check("n_units", 2416, len(units))
for reg, n in [("amygdala", 622), ("entorhinal cortex", 464), ("hippocampus", 634),
               ("parahippocampal cortex", 419), ("piriform cortex", 277)]:
    check(f"n_units {reg}", n, int((units.region == reg).sum()))
check("physiology rows = 2416 units x 128 trials", 2416 * 128, len(ph))
check("behavior rows = 27 x 16 - 1 (session 1 had no control)", 27 * 16 - 1, len(be))
# Paper: "liked the odours in 64.8 +- 2.0% of cases", "correctly identified them in 74.1 +- 1.5%"
for col, mean, sem in [("liked_pct_0_100", 64.8, 2.0), ("correct_identification_pct_0_100", 74.1, 1.5)]:
    v = be[col].dropna()
    check(f"{col} mean +- sem (paper {mean} +- {sem})", [mean, sem],
          [round(float(v.mean()), 1), round(float(v.std(ddof=1) / np.sqrt(len(v))), 1)])
# Values on a 25 % grid (4 presentations per task) and within 0-100
for col in ["liked_pct_0_100", "correct_identification_pct_0_100"]:
    v = be[col].dropna()
    check(f"{col} in 0..100 and multiple of 25", True, bool(((v % 25) == 0).all() and v.between(0, 100).all()))
# Each 16-trial cycle contains every stimulus once, for every unit
cyc = ph.groupby(["Subject", "presentation_cycle"])["Stimulus"].agg(lambda s: tuple(sorted(s)))
check("every cycle of every unit holds stimuli 1..16 once", True, bool((cyc == tuple(range(1, 17))).all()))
check("distinct trial orders (paper: 27 sessions)", 27, int(units.trial_sequence_id.nunique()))
# Sessions -> participants: 27 sessions over 17 participants
check("sessions per participant sum", 27, int(be.groupby("Subject").session.nunique().sum()))
check("spike counts non-negative integers", True,
      bool((ph.spike_count_0_2s >= 0).all() and (ph.spike_count_0_2s % 1 == 0).all()))
check("firing_rate_Hz == spike_count_0_2s / 2", True, bool(np.allclose(ph.firing_rate_Hz, ph.spike_count_0_2s / 2)))

# Spot checks: random rows re-read from raw files
rng = np.random.default_rng(0)
m = sio.loadmat(HERE / "Fig-1-f-behavior.mat")
pid = h5py.File(HERE / "participant_id.mat", "r")["participant_id"][()].ravel()
spots = []
for i in rng.choice(len(be), 8, replace=False):
    r = be.iloc[i]
    s, o = int(r.session) - 1, int(r.Stimulus) - 1
    raw = [m["stim_liked_percent"][s, o], m["stim_correct_percent"][s, o]]
    got = [r.liked_pct_0_100, r.correct_identification_pct_0_100]
    ok = all((np.isnan(a) and np.isnan(b)) or a == b for a, b in zip(raw, got)) and r.Subject == f"P{int(pid[s]):02d}"
    spots.append({"table": "behavior_1", "row": {k: (None if pd.isna(v) else v) for k, v in r.to_dict().items()},
                  "raw": [None if np.isnan(x) else float(x) for x in raw], "pass": bool(ok)})
cache = {}
for i in rng.choice(len(ph), 8, replace=False):
    r = ph.iloc[i]
    abbr, idx = r.Subject.split("_")
    if abbr not in cache:
        cache[abbr] = sio.loadmat(HERE / f"Fig-2-b-binned-{abbr}.mat", squeeze_me=True, struct_as_record=False)
    mm = cache[abbr]
    u, t = int(idx) - 1, int(r.trial) - 1
    rawv = float(mm["binned_data"][u][t]); rawlab = int(mm["binned_labels"].odorID[u][t])
    ok = rawlab == r.Stimulus and round(rawv * 2000) == r.spike_count_0_2s
    spots.append({"table": "physiology_1", "row": r.to_dict(), "raw": {"binned_value": rawv, "odorID": rawlab},
                  "pass": bool(ok)})
check("spot checks (16 random rows vs raw)", 16, sum(s["pass"] for s in spots))

report = {"archive": "kehl_2024", "checks": checks, "spot_checks": spots,
          "n_pass": sum(c["pass"] for c in checks), "n_checks": len(checks)}
(HERE / "qc_report.json").write_text(json.dumps(report, indent=1, default=lambda x: x.item() if hasattr(x, "item") else str(x)) + "\n")
for c in checks:
    print("PASS" if c["pass"] else "FAIL", c["check"], c["observed"])
print(f"{report['n_pass']}/{report['n_checks']} checks pass")
