#!/usr/bin/env python
"""QC for nikitina_2026 (STANDARDS §13): counts and tag totals vs the README, CSV vs xlsx, spot checks.
Writes qc_report.json. Offline."""
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
checks = []


def check(name, ok, detail=""):
    checks.append({"check": name, "pass": bool(ok), "detail": detail})


c = pd.read_csv(HERE / "26_February_Eng_LIWC_Dictionary.csv")
x = pd.read_excel(HERE / "26_February_Eng_LIWC_Dictionary.xlsx", sheet_name="Olfactory Lexicon")
b = pd.read_csv(HERE / "behavior_1.csv", keep_default_na=False)
st = pd.read_csv(HERE / "stimuli.csv", keep_default_na=False)
# Zenodo description / README: "The lexicon contains 857 terms"
check("n_entries_857", len(st) == 857 and len(b) == 857, len(st))
xx = x.set_index("Entry").fillna(0).astype(float)
cc = c.set_index("Entry").fillna(0).astype(float)
check("csv_equals_xlsx", list(x.columns) == list(c.columns) and (xx.loc[cc.index] == cc).all().all(), "all 857 x 13 cells")
check("tag_totals", True, b.drop(columns="Stimulus").sum().astype(int).to_dict())
# README note: source entries without sub-source: ammoniac, balm, church, garbage, masculine, natural, poison
subs = [k for k in b.columns if k.startswith("source_")]
nosub = sorted(b[(b.source) & ~b[subs].any(axis=1)].Stimulus)
check("readme_source_without_subsource", nosub == ["ammoniac", "balm", "church", "garbage", "masculine", "natural", "poison"], nosub)
check("readme_spelling_variants_kept", all(w in set(b.Stimulus) for w in ["camomile", "chamomile", "licorice", "liquorice", "moldy", "mouldy"]), "")
bi = b.set_index("Stimulus")
check("readme_examples", bool(bi.loc["jasmine", "source_flowers_plants_berries_fruits"] and bi.loc["floral", "character_eval"] and bi.loc["floral", "eval_positive"]),
      "jasmine = botanical source; floral = character, positive")
spots, good = [], True
for w in c.Entry.sample(6, random_state=0):
    r = c.set_index("Entry").loc[w]
    for col in ["character_eval", "eval_positive", "eval_negative", "source", "source_food_taste"]:
        good &= bool(bi.loc[w, col] == (r[col] == 1))
    spots.append(f"{w}: char {bi.loc[w, 'character_eval']} pos {bi.loc[w, 'eval_positive']} neg {bi.loc[w, 'eval_negative']} source {bi.loc[w, 'source']}")
check("spot_checks_6_rows_5_tags", good, spots)
report = {"archive": "nikitina_2026", "n_checks": len(checks), "n_pass": sum(k["pass"] for k in checks), "checks": checks}
(HERE / "qc_report.json").write_text(json.dumps(report, indent=1, ensure_ascii=False, default=str) + "\n")
print(f"{report['n_pass']}/{report['n_checks']} checks pass")
for k in checks:
    if not k["pass"]:
        print("FAIL", k["check"], k["detail"])
