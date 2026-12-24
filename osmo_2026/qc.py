#!/usr/bin/env python
"""QC for osmo_2026: counts vs the README, spot checks against the raw xlsx/json. Writes qc_report.json."""
import json
import random
from pathlib import Path

import openpyxl
import pandas as pd

HERE = Path(__file__).resolve().parent
st = pd.read_csv(HERE / "stimuli.csv")
b1 = pd.read_csv(HERE / "behavior_1.csv")
b2 = pd.read_csv(HERE / "behavior_2.csv")
tax = json.loads((HERE / "taxonomy.json").read_text())
ws = openpyxl.load_workbook(HERE / "taxonomy.xlsx", read_only=True)["Examples"]
ex = {i: [(" ".join(str(v).split()) if v is not None else None) for v in r[:5]]
      for i, r in enumerate(ws.iter_rows(values_only=True), start=1)}

checks = []
def check(name, expected, observed):
    checks.append({"check": name, "expected": expected, "observed": observed, "pass": expected == observed})

# README: "11 Grand Families, 63 Subfamilies, and 138 additional descriptors, plus 27 textures and 15 sensations"
counts = st["stimulus_type"].value_counts().to_dict()
for typ, n in [("grand_family", 11), ("subfamily", 63), ("descriptor", 138), ("texture", 27), ("sensation", 15)]:
    check(f"n_{typ} (README)", n, int(counts.get(typ, 0)))
nonempty = [i for i, r in ex.items() if i > 1 and any(r)]
check("example rows non-empty", 398, len(nonempty))
check("example rows with an object smell (3 rows have none and are dropped)", 395, int(b1["example_row"].nunique()))
check("hierarchy rows = SUB_TO_GRAND", 63, len(b2))
check("every subfamily has a grand-family parent", True, bool(st.loc[st.stimulus_type == "subfamily", "grand_family"].notna().all()))
check("all behavior_1 terms are vocabulary stimuli", True, bool(set(b1["term"]) <= set(st.loc[st.stimulus_type != "object_smell", "Stimulus"])))

# Spot checks: 8 random example rows, rebuild the profile from the raw xlsx and compare.
rng = random.Random(20261223)
spots = []
for row in rng.sample(sorted(b1["example_row"].unique().tolist()), 8):
    raw = ex[row]
    sub = b1[b1.example_row == row]
    terms_raw = []
    for cell in raw[:4]:
        if cell:
            terms_raw += [t.strip().strip("[]").strip() for t in cell.split(",")]
    name = st.set_index("Stimulus").loc[sub["Stimulus"].iloc[0], "name"]
    ok = (sorted(terms_raw) == sorted(sub["term_name"])) and name == raw[4]
    spots.append({"xlsx_row": row, "raw": raw, "archive_object": name, "archive_terms": sub["term_name"].tolist(), "pass": ok})
# Spot checks of the hierarchy against taxonomy.json
for s in rng.sample(sorted(tax["SUB_TO_GRAND"]), 5):
    r = b2.merge(st[["Stimulus", "name"]], on="Stimulus").set_index("name").loc[s]
    spots.append({"subfamily": s, "json_parent": tax["SUB_TO_GRAND"][s], "archive_parent": r["parent_name"],
                  "pass": r["parent_name"] == tax["SUB_TO_GRAND"][s]})

rep = {"archive": "osmo_2026", "checks": checks, "spot_checks": spots,
       "all_pass": all(c["pass"] for c in checks) and all(s["pass"] for s in spots)}
(HERE / "qc_report.json").write_text(json.dumps(rep, indent=1, ensure_ascii=False) + "\n")
print(json.dumps({"all_pass": rep["all_pass"], "failed": [c for c in checks if not c["pass"]] + [s for s in spots if not s["pass"]]}, indent=1))
