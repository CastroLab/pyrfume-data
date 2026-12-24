#!/usr/bin/env python
"""QC for kim_2026 (STANDARDS §13). Reads raw + processed files, writes qc_report.json. Offline."""
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
RK = dict(encoding="utf-8-sig")
checks = []


def check(name, ok, detail=""):
    checks.append({"check": name, "pass": bool(ok), "detail": str(detail)})


summary = json.loads((HERE / "summary.json").read_text(encoding="utf-8-sig"))
st = pd.read_csv(HERE / "stimuli.csv")
mx = pd.read_csv(HERE / "mixtures.csv")
sj = pd.read_csv(HERE / "subjects.csv")
b1 = pd.read_csv(HERE / "behavior_1.csv")
b2 = pd.read_csv(HERE / "behavior_2.csv")
raw_resp = pd.read_csv(HERE / "responses.csv", **RK)
raw_rat = pd.read_csv(HERE / "ratings.csv", **RK)
raw_notes = pd.read_csv(HERE / "recipe_notes.csv", **RK)
raw_part = pd.read_csv(HERE / "participants.csv", **RK)
raw_perf = pd.read_csv(HERE / "perfumes.csv", **RK)

# Counts against the source's own summary.json / README (100 perfumes, 104 participants, 1,000 evaluations, 16,000 ratings)
check("n_perfumes", len(st) == summary["n_perfumes"] == 100, f"{len(st)} vs summary {summary['n_perfumes']}")
check("n_participants", len(sj) == summary["n_participants"] == 104, f"{len(sj)} vs summary {summary['n_participants']}")
check("n_responses", len(b1) == summary["n_responses"] == 1000, f"{len(b1)} vs summary {summary['n_responses']}")
check("n_ratings", len(b2) == summary["n_ratings"] == 16000, f"{len(b2)} vs summary {summary['n_ratings']}")
check("structurally_complete", int(st["structurally_complete"].sum()) == summary["structurally_complete"],
      f"{int(st['structurally_complete'].sum())} vs summary {summary['structurally_complete']}")
check("10_evaluations_per_perfume", (b1.groupby("Stimulus").size() == 10).all(), "README: 'Each was evaluated by 10 participants'")
check("16_keywords_per_evaluation", (b2.groupby("response_id").size() == 16).all(), "README: '4 input keywords and 12 distractors'")
roles = b2.groupby("response_id")["keyword_role"].value_counts().unstack()
check("roles_per_evaluation_4_4_8", ((roles["input"] == 4) & (roles["far_distractor"] == 4) & (roles["random_distractor"] == 8)).all(), "")
check("n_mixture_components", len(mx) == len(raw_notes) == int(st["n_notes"].sum()), f"{len(mx)} components")
check("unresolved_components_all", "CID" not in mx.columns and mx["name"].notna().all(), f"{mx['name'].nunique()} distinct note names, no CIDs")

# Value ranges
check("preference_range_0_5", b1["preference_0_5"].between(0, 5).all() and b1["preference_0_5"].notna().all(),
      b1["preference_0_5"].value_counts().sort_index().to_dict())
check("similarity_range_0_10", b2["similarity_0_10"].between(0, 10).all() and b2["similarity_0_10"].notna().all(),
      f"min {b2['similarity_0_10'].min()} max {b2['similarity_0_10'].max()}")
check("usage_freq_range_1_5", sj["usage_freq_1_5"].between(1, 5).all(), "")
check("references", set(b1.Stimulus) <= set(st.Stimulus) and set(b2.Stimulus) <= set(st.Stimulus)
      and set(b1.Subject) <= set(sj.Subject) and set(b2.Subject) <= set(sj.Subject), "")
check("free_text_len_matches", (b1["free_text_ko"].fillna("").str.len() == b1["free_text_len"]).all(), "")

# Random row spot checks against raw (seeded, 10 rows per table)
rng = np.random.default_rng(20261223)
ok = []
for i in rng.choice(len(raw_resp), 10, replace=False):
    r = raw_resp.iloc[i]
    p = b1[b1.response_id == r.response_id].iloc[0]
    ok.append(p.Stimulus == r.perfume_id and p.Subject == r.participant_id and p.preference_0_5 == r.preference
              and p.trial_index == r.trial_index and p.free_text_ko == str(r.free_text_ko).strip())
check("spot_behavior_1", all(ok), f"{sum(ok)}/10 rows match responses.csv")
ok = []
for i in rng.choice(len(raw_rat), 10, replace=False):
    r = raw_rat.iloc[i]
    p = b2[(b2.response_id == r.response_id) & (b2.raw_dimension == r.dimension) & (b2.slot == r.slot)].iloc[0]
    ok.append(p.similarity_0_10 == r.score and p.keyword_ko == r.keyword_ko and p.keyword_role == r.role)
check("spot_behavior_2", all(ok), f"{sum(ok)}/10 rows match ratings.csv")
ok = []
for i in rng.choice(len(raw_notes), 10, replace=False):
    r = raw_notes.iloc[i]
    p = mx[(mx.Mixture == r.perfume_id) & (mx.note_id == r.note_id) & (mx.name == r.note.strip()) & (mx.position == r.position)]
    ok.append(len(p) >= 1 and np.isclose(p.iloc[0].concentration_recipe_fraction, r.weight))
check("spot_mixtures", all(ok), f"{sum(ok)}/10 rows match recipe_notes.csv")
ok = []
for i in rng.choice(len(raw_part), 10, replace=False):
    r = raw_part.iloc[i]
    p = sj[sj.Subject == r.participant_id].iloc[0]
    ok.append(p.age_group == r.age_group and p.raw_gender == r.gender and p.usage_freq_1_5 == r.usage_freq)
check("spot_subjects", all(ok), f"{sum(ok)}/10 rows match participants.csv")
ok = []
for i in rng.choice(len(raw_perf), 10, replace=False):
    r = raw_perf.iloc[i]
    p = st[st.Stimulus == r.perfume_id].iloc[0]
    ok.append(p.persona_ko == r.persona_ko and p.material_ko == r.material_ko and p.place_ko == r.place_ko and p.n_notes == r.n_notes)
check("spot_stimuli", all(ok), f"{sum(ok)}/10 rows match perfumes.csv")

# Input keywords in behavior_2 are the perfume's own prompt keywords
inp = b2[b2.is_input].merge(st, on="Stimulus")
col = {"persona": "persona_ko", "material": "material_ko", "temporal": "temporal_ko", "place": "place_ko"}
prompt = inp.apply(lambda r: str(r[col[r.dimension]]).strip(), axis=1)
exact = inp["keyword_ko"] == prompt
# The displayed keyword differs from the prompt text for 8 (perfume, dimension) pairs in the source
# (spacing, one shortened and one truncated sentence). Accept those only when, ignoring spaces, one
# string is a prefix of the other; list them in the report.
nos = lambda x: re.sub(r"\s+", "", x)
near = [(a, b) for a, b in zip(inp["keyword_ko"].map(nos), prompt.map(nos))]
near_ok = pd.Series([a.startswith(b) or b.startswith(a) for a, b in near], index=inp.index)
diff = inp.loc[~exact, ["Stimulus", "dimension"]].drop_duplicates().apply(tuple, axis=1).tolist()
check("input_keyword_is_prompt", (exact | near_ok).all(),
      f"{int(exact.sum())}/{len(exact)} exact; the rest differ only in spacing/truncation for (perfume, dimension) {diff}")

report = {"archive": "kim_2026", "n_checks": len(checks), "n_pass": sum(c["pass"] for c in checks), "checks": checks}
(HERE / "qc_report.json").write_text(json.dumps(report, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
for c in checks:
    print(("PASS " if c["pass"] else "FAIL ") + c["check"], c["detail"])
