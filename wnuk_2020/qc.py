#!/usr/bin/env python
"""QC for wnuk_2020 (STANDARDS §13): counts, symmetry, range, exact matrix reconstruction, spot checks.
Writes qc_report.json. Offline."""
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
checks = []


def check(name, ok, detail=""):
    checks.append({"check": name, "pass": bool(ok), "detail": str(detail)})


m = pd.read_csv(HERE / "chao_jaccard.csv", index_col=0, skipinitialspace=True)
m.index, m.columns = m.index.str.strip(), m.columns.str.strip()
st = pd.read_csv(HERE / "stimuli.csv")
b = pd.read_csv(HERE / "behavior_1.csv")
n = len(st)
check("n_terms_22", n == 22 and list(st.Stimulus) == list(m.index), "same order as the matrix")
check("n_pairs_231", len(b) == n * (n - 1) // 2, f"{len(b)} = 22*21/2")
check("pairs_unique_unordered", not b.apply(lambda r: frozenset((r.StimulusA, r.StimulusB)), axis=1).duplicated().any() and (b.StimulusA != b.StimulusB).all(), "")
a = m.to_numpy(dtype=float)
check("source_symmetric_unit_diagonal", np.array_equal(a, a.T) and (np.diag(a) == 1).all(), "")
v = b.chao_jaccard_similarity_0_1
check("range_0_1", v.between(0, 1).all(), f"{v.min()}-{v.max()}")
r = pd.DataFrame(np.eye(n), index=m.index, columns=m.columns)
for _, x in b.iterrows():
    r.loc[x.StimulusA, x.StimulusB] = r.loc[x.StimulusB, x.StimulusA] = x.chao_jaccard_similarity_0_1
check("matrix_reconstructed_exactly", np.array_equal(r.to_numpy(), a), "long table -> 22x22 matrix equals chao_jaccard.csv")
rng = np.random.default_rng(0)
idx = sorted(int(i) for i in rng.choice(len(b), 10, replace=False))
ok = sum(float(m.loc[b.iloc[i].StimulusA, b.iloc[i].StimulusB]) == b.iloc[i].chao_jaccard_similarity_0_1 for i in idx)
check("spot_check_10", ok == 10, f"rows {idx}")
check("readme_spellings_4", (st.spelling_readme.fillna("") != "").sum() == 4, "heuun, men heuun, ap cheun, men ap cheun")
rep = {"archive": "wnuk_2020", "n_checks": len(checks), "n_pass": sum(c["pass"] for c in checks), "checks": checks}
(HERE / "qc_report.json").write_text(json.dumps(rep, indent=1, ensure_ascii=False) + "\n")
print(f"{rep['n_pass']}/{rep['n_checks']} checks pass")
for c in checks:
    if not c["pass"]:
        print("FAIL", c["check"], c["detail"])
