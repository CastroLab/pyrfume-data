#!/usr/bin/env python
"""QC for moss_2016: reconcile processed tables with the paper and the raw docx. Writes qc_report.json."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.dont_write_bytecode = True  # keep the archive free of __pycache__
from main import read_docx_table  # noqa: E402

HERE = Path(__file__).resolve().parent
checks = []


def check(name, expected, observed, ok=None, note=""):
    ok = (expected == observed) if ok is None else bool(ok)
    checks.append({"check": name, "expected": expected, "observed": observed, "pass": ok, "note": note})


st = pd.read_csv(HERE / "stimuli.csv")
b = pd.read_csv(HERE / "behavior_1.csv", index_col=0)

# Paper: "Two-hundred commercially available odorants (100 food-related and 100 non-food-related)"
check("n_stimuli", 200, len(st))
check("behavior rows (one per odour)", 200, len(b))
check("no missing values", 0, int(b.isna().sum().sum()))
# Scales (paper, Scoring protocol): 1-7 Likert; hedonic strength 0-3; verbalisability 0-3
for c in b.columns:
    lo, hi = {"_1_7": (1, 7), "_0_3": (0, 3)}.get(c[-4:], (0, 120))
    check(f"{c} within [{lo}, {hi}]", True, bool(b[c].between(lo, hi).all()),
          note=f"observed {b[c].min()}..{b[c].max()}")

# Paper Table 2: correlation matrix (r) of the 200 odour means. Values from the article XML.
order = ["familiarity_1_7", "intensity_1_7", "pleasantness_1_7", "complexity_1_7", "irritability_1_7",
         "frequency_1_7", "describability_1_7", "context_availability_1_7", "age_of_acquisition_years",
         "verbalisability_0_3"]
paper_lower = [
    [0.05],
    [0.73, -0.53],
    [-0.40, 0.64, -0.63],
    [-0.68, 0.61, -0.98, 0.66],
    [0.92, -0.08, 0.77, -0.50, -0.73],
    [0.94, 0.09, 0.67, -0.42, -0.62, 0.92],
    [0.95, 0.09, 0.66, -0.40, -0.61, 0.93, 0.97],
    [-0.91, 0.03, -0.72, 0.45, 0.69, -0.88, -0.89, -0.90],
    [0.88, 0.15, 0.54, -0.28, -0.50, 0.82, 0.88, 0.90, -0.86],
]
r = b[order].corr()
diffs = []
for i, row in enumerate(paper_lower, start=1):
    for j, pv in enumerate(row):
        diffs.append(abs(round(float(r.iloc[i, j]), 2) - pv))
check("Table 2 correlations reproduced (45 pairs, max |diff|)", "<= 0.02", round(max(diffs), 2),
      ok=max(diffs) <= 0.02, note="Means in the appendix are rounded to 2 decimals, so r can differ by ~0.01")
# Paper: intensity ~ pleasantness linear R2 = 0.28, quadratic R2 = 0.47; intensity ~ hedonic strength R2 = 0.48
x, y = b.pleasantness_1_7, b.intensity_1_7
r2_lin = np.corrcoef(x, y)[0, 1] ** 2
yh = np.polyval(np.polyfit(x, y, 2), x)
r2_quad = 1 - ((y - yh) ** 2).sum() / ((y - y.mean()) ** 2).sum()
r2_hs = np.corrcoef(b.hedonic_strength_0_3, y)[0, 1] ** 2
for name, pv, ov in [("R2 intensity~pleasantness linear", 0.28, r2_lin),
                     ("R2 intensity~pleasantness quadratic", 0.47, r2_quad),
                     ("R2 intensity~hedonic strength linear", 0.48, r2_hs)]:
    check(name, pv, round(float(ov), 2), ok=abs(ov - pv) <= 0.015)
check("odour 17 is Cabbage (paper)", "Cabbage", st.loc[st.Stimulus == 17, "name"].item())

# Spot checks: 8 random rows re-read from the docx
rows = read_docx_table(HERE / "DataSheet1.docx")[2:]
rng = np.random.default_rng(0)
spots = []
for i in sorted(rng.choice(200, 8, replace=False).tolist()):
    raw = rows[i]
    got = [st.iloc[i]["name"]] + [f"{v:.2f}" for v in b.iloc[i].tolist()]
    spots.append({"stimulus": i + 1, "raw": raw, "processed": got, "pass": raw == got})
check("spot checks (8 random rows vs docx, all columns)", 8, sum(s["pass"] for s in spots))

report = {"archive": "moss_2016", "checks": checks, "spot_checks": spots,
          "n_pass": sum(c["pass"] for c in checks), "n_checks": len(checks)}
(HERE / "qc_report.json").write_text(json.dumps(report, indent=1, default=lambda x: x.item() if hasattr(x, "item") else str(x)) + "\n")
for c in checks:
    print("PASS" if c["pass"] else "FAIL", c["check"], c["observed"])
print(f"{report['n_pass']}/{report['n_checks']} checks pass")
