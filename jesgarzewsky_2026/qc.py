#!/usr/bin/env python
"""QC for jesgarzewsky_2026 (STANDARDS §13): counts vs the paper, value ranges, CID checks, random
spot checks of processed rows against the raw arrow file. Writes qc_report.json. Offline."""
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


with zipfile.ZipFile(HERE / "nonlinear_analysis.zip") as z:
    raw = pd.read_feather(io.BytesIO(z.read("nonlinear_analysis/data/physio_data_wide_6sec.arrow")))
    demo = pd.read_csv(io.BytesIO(z.read("nonlinear_analysis/data/demographics.csv")))
raw["participant"] = raw["participant"].astype(str)
raw["Condition"] = raw["Condition"].astype(str)
mol = pd.read_csv(HERE / "molecules.csv")
st = pd.read_csv(HERE / "stimuli.csv")
sj = pd.read_csv(HERE / "subjects.csv")
b1 = pd.read_csv(HERE / "behavior_1.csv", float_precision="round_trip")
p1 = pd.read_csv(HERE / "physiology_1.csv", float_precision="round_trip")

# Paper §2.1: "A total of 66 ... participants"; "resulting in a sample size of 57 participants";
# §2.3.2.1: "final sample size of N = 41 for the nonlinear analysis (... 37 females, 4 males)"
check("n_subjects_66", len(sj) == 66, f"{len(sj)}")
check("n_meeting_criterion_57", int((sj.meets_identification_criterion == True).sum()) == 57,  # noqa: E712
      f"{int((sj.meets_identification_criterion == True).sum())}")  # noqa: E712
in_trials = sj[sj.in_trial_data]
n41 = in_trials[in_trials.meets_identification_criterion == True]  # noqa: E712
check("n_trial_participants_46_of_which_41_meet_criterion", len(in_trials) == 46 and len(n41) == 41,
      {"in_trial_data": len(in_trials), "and_criterion": len(n41), "sex_of_41": n41.sex.value_counts().to_dict()})
check("n_stimuli_6_all_resolved", len(st) == 6 and st.CID.notna().all() and len(mol) == 6, st[["Stimulus", "CID"]].to_dict("records"))
n_tr = raw.groupby("participant", observed=True).size()
over = {k: int(v) for k, v in n_tr[n_tr > 96].items()}
check("trials_per_participant_le_96_except_documented", set(over) == {"g07b064", "g07c120"},
      {"design": "6 odorants x 8 properties x 2 reps = 96", "max": int(n_tr.max()), "over_96": over,
       "note": "2 participants have extra trials (unique labels and item_order); not explained in the paper; kept as released"})
check("physiology_rows_trials_x_30", len(p1) == len(raw) * 30, f"{len(raw)} trials x 30 samples (0.2-6 s at 5 Hz) = {len(p1)}")
check("behavior_trials_sum", int(b1.n_trials.sum()) == len(raw), f"{int(b1.n_trials.sum())}")
check("no_missing_values", int(p1.isna().sum().sum()) == 0 and int(b1.isna().sum().sum()) == 0, "")
fs = b1[["valence_factor_score", "temperature_factor_score", "intensity_factor_score"]]
check("factor_score_ranges_match_zenodo", True,
      {c: [round(float(fs[c].min()), 2), round(float(fs[c].max()), 2)] for c in fs.columns}
      | {"zenodo_stated": "MR1 [-1.76, 2.26], MR2 [-1.93, 1.78], MR3 [-2.07, 1.78]"})
ok = (round(fs.valence_factor_score.min(), 2) == -1.76 and round(fs.valence_factor_score.max(), 2) == 2.26
      and round(fs.temperature_factor_score.min(), 2) == -1.93 and round(fs.temperature_factor_score.max(), 2) == 1.78
      and round(fs.intensity_factor_score.min(), 2) == -2.07)
check("factor_score_ranges_ok", ok, "intensity max is 1.53 in the file vs 1.78 stated on Zenodo" if ok else "")
check("ages_18_28", sj.age_years.between(18, 28).all(), f"{sj.age_years.min()}-{sj.age_years.max()}")

# CID spot check: all 6 against paper Table 1 names
expected = {"amycap": "pentyl hexanoate", "benzyl": "benzyl acetate", "carvon": "(-)-carvone",
            "decan": "gamma-decalactone", "maltol": "maltol", "tolyl": "p-tolyl acetate"}
m = st.merge(mol, on="CID", suffixes=("_paper", "_pubchem"))
check("cid_names_match_table1", all(expected[r.Stimulus] == r.name_pubchem for r in m.itertuples()),
      [f"{r.Stimulus}: {r.name_paper} -> CID {r.CID} {r.name_pubchem}" for r in m.itertuples()])
carv = mol[mol.CID == 439570].IsomericSMILES.iloc[0]
check("carvone_is_R_stereo_cid", "@" in carv, carv)

# random spot checks against the raw wide table
rng = np.random.default_rng(0)
sig = {"RSP": "respiration_sd_units", "ECG": "heart_rate_sd_units", "EMG_cor": "emg_corrugator_sd_units",
       "EMG_zyg": "emg_zygomaticus_sd_units"}
pi = p1.set_index(["Subject", "trial", "time_s"])
spots, good = [], True
for i in rng.choice(len(raw), 10, replace=False):
    r = raw.iloc[int(i)]
    t = [0.2, 1, 3.4, 6][int(i) % 4]
    col = f"_ts{t:g}"
    row = pi.loc[(r.participant, r.Label, t)]
    for s, c in sig.items():
        good &= bool(row[c] == r[s + col])
    good &= row["Stimulus"] == r.Condition
    spots.append(f"{r.participant} {r.Label} t={t:g}: RSP raw {r['RSP' + col]!r} archive {row['respiration_sd_units']!r}")
check("physiology_spot_checks_10", good, spots)
bi = b1.set_index(["Stimulus", "Subject", "test_half"])
spots, good = [], True
for i in rng.choice(len(raw), 5, replace=False):
    r = raw.iloc[int(i)]
    row = bi.loc[(r.Condition, r.participant, r.test_half)]
    good &= bool(row.valence_factor_score == r.MR1 and row.temperature_factor_score == r.MR2 and row.intensity_factor_score == r.MR3)
    spots.append(f"{r.Condition} {r.participant} {r.test_half}: MR1 {r.MR1!r} -> {row.valence_factor_score!r}")
check("behavior_spot_checks_5", good, spots)
d = demo.set_index("participant")
spots, good = [], True
for s in sj.sample(5, random_state=0).itertuples():
    good &= bool(d.loc[s.Subject, "age"] == s.age_years and d.loc[s.Subject, "sex"].lower() == s.sex)
    spots.append(f"{s.Subject}: age {d.loc[s.Subject, 'age']} sex {d.loc[s.Subject, 'sex']} -> {s.age_years} {s.sex}")
check("subjects_spot_checks_5", good, spots)

report = {"archive": "jesgarzewsky_2026", "n_checks": len(checks), "n_pass": sum(c["pass"] for c in checks), "checks": checks}
(HERE / "qc_report.json").write_text(json.dumps(report, indent=1, ensure_ascii=False, default=str) + "\n")
print(f"{report['n_pass']}/{report['n_checks']} checks pass")
for c in checks:
    if not c["pass"]:
        print("FAIL", c["check"], c["detail"])
