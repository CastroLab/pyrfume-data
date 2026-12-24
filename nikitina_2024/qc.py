#!/usr/bin/env python
"""QC for nikitina_2024 (STANDARDS §13): counts, tag totals, xlsx vs the lossy CSV export, spot checks.
Writes qc_report.json. Offline."""
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
checks = []


def check(name, ok, detail=""):
    checks.append({"check": name, "pass": bool(ok), "detail": detail})


x = pd.read_excel(HERE / "Olfactory_lexicon_Version_2_0.xlsx")
c = pd.read_csv(HERE / "Olfactory_lexicon_Version_2_0.csv", encoding="utf-8-sig")
b = pd.read_csv(HERE / "behavior_1.csv")
st = pd.read_csv(HERE / "stimuli.csv")
W = "Словарная единица"
# Zenodo description: "лексико-семантическую классификацию русской ольфакторной лексики (N = 975)"
check("n_entries_975", len(st) == 975 and len(b) == 975, len(st))
check("tag_totals", True, b.drop(columns="Stimulus").sum().astype(int).to_dict())
check("untagged_entries", True, int((b.drop(columns="Stimulus").sum(axis=1) == 0).sum()))
# CSV export is lossy: compare
xi = x.set_index(W)
ci = c.set_index(W)
same_words = set(xi.index) == set(ci.index)
num_cols = [k for k in x.columns[1:] if k not in ("характер", "акт_излучение")]
xlsx_num = int(x[num_cols].notna().sum().sum())
csv_num = int(ci[num_cols].sum().sum())
check("csv_export_lossy_documented", same_words and csv_num == 0 and xlsx_num > 0,
      f"same {len(ci)} words; numeric-stored tag cells: xlsx {xlsx_num}, csv {csv_num} (CSV drops them)")
txt_ok = all(int(ci.loc[w, k]) == int(str(xi.loc[w, k]).strip() == "1") for k in ("характер", "акт_излучение") for w in xi.index)
check("csv_agrees_on_text_columns", txt_ok, "характер and акт_излучение agree between xlsx and csv")
# spot checks
bi = b.set_index("Stimulus")
cols = {"характер": "character_eval", "оцен_приятный": "eval_pleasant", "источник": "source",
        "происх_пищевое_вкусовое": "origin_food_taste", "происх_цветы, растения": "origin_flowers_plants"}
spots, good = [], True
for w in x[W].sample(6, random_state=0):
    for src, col in cols.items():
        good &= bool(bi.loc[w, col] == (str(xi.loc[w, src]).strip() in ("1", "1.0")))
    spots.append(f"{w}: " + ", ".join(f"{col}={bi.loc[w, col]}" for col in cols.values()))
check("spot_checks_6_rows_5_tags", good, spots)
# known example from the docstring
check("example_abrikos", bool(bi.loc["абрикос", "source"] and bi.loc["абрикос", "origin_food_taste"]), "абрикос: source + food origin")
report = {"archive": "nikitina_2024", "n_checks": len(checks), "n_pass": sum(k["pass"] for k in checks), "checks": checks}
(HERE / "qc_report.json").write_text(json.dumps(report, indent=1, ensure_ascii=False, default=str) + "\n")
print(f"{report['n_pass']}/{report['n_checks']} checks pass")
for k in checks:
    if not k["pass"]:
        print("FAIL", k["check"], k["detail"])
