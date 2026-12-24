#!/usr/bin/env python
"""QC for brandao_2025: per-item counts vs the article's Table 3, spot checks vs raw; writes qc_report.json."""
import json
import random
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
checks = []


def check(name, ok, detail=""):
    checks.append({"check": name, "pass": bool(ok), "detail": str(detail)})


b = pd.read_csv(HERE / "behavior_1.csv")
st = pd.read_csv(HERE / "stimuli.csv")
raw = pd.read_csv(HERE / "peerj-104137-raw_data_sniffing_data.csv", sep=";")
# Table 3, "Individuals who correctly identified the item": counts as printed
TABLE3 = {"orange": 144, "peppermint": 141, "cinnamon": 140, "fish": 140, "clove": 133, "banana": 132, "rose": 123,
          "lemon": 122, "anise": 121, "leather": 119, "pineapple": 116, "garlic": 115, "coffee": 113, "licorice": 109,
          "turpentine": 104, "apple": 81}
got = b.groupby("Stimulus").correct.sum().to_dict()
check("table3_counts_all_16_items", got == TABLE3, json.dumps({k: (got.get(k), v) for k, v in TABLE3.items()}))
check("n_subjects_144", b.Subject.nunique() == 144)
check("n_rows_2304", len(b) == 144 * 16)
check("n_stimuli_16", len(st) == 16 and sorted(st.item_number) == list(range(1, 17)))
check("orange_reconstructed_only", set(b[b.reconstructed].Stimulus) == {"orange"} and b[b.reconstructed].correct.all())
alias = {"clove": "cloves", "licorice": "liquorice"}
rng = random.Random(0)
spots = []
obs = b[~b.reconstructed]
for i in rng.sample(range(len(obs)), 8):
    r = obs.iloc[i]
    v = raw.loc[raw.iloc[:, 0] == r.Subject, alias.get(r.Stimulus, r.Stimulus)].iloc[0]
    spots.append({"row": r.to_dict(), "raw": int(v), "ok": bool(v) == bool(r.correct)})
check("spot_checks", all(s["ok"] for s in spots), json.dumps(spots, default=str))
tot = b.groupby("Subject").correct.sum()
obs_ = {"total_score_mean": round(float(tot.mean()), 3), "total_score_min": int(tot.min()), "total_score_max": int(tot.max())}
rep = {"archive": "brandao_2025", "all_pass": all(c["pass"] for c in checks), "checks": checks, "observations": obs_}
(HERE / "qc_report.json").write_text(json.dumps(rep, indent=1, sort_keys=True) + "\n")
print({c["check"]: c["pass"] for c in checks}, obs_)
