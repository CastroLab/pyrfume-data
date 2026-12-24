#!/usr/bin/env python
"""QC for oleszkiewicz_2019; writes qc_report.json."""
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
PCT = ["p05_score", "p10_score", "p25_score", "p50_score", "p75_score", "p90_score", "p95_score"]

# Tenth percentile of TDI, pooled sexes, as stated in the Results text.
TEXT_P10_TDI = {"A": 19.4, "B": 28.5, "C": 30.75, "D": 30.5, "E": 28.15, "F": 27.25, "G": 24.88, "H": 19.2, "I": 13}
# Group sizes stated in Statistical analyses (subjects per age group, any test).
TEXT_GROUP_N = {"A": 889, "B": 1750, "C": 2995, "D": 1102, "E": 847, "F": 737, "G": 464, "H": 212, "I": 143}
# Five cells read off Table 1 in the PMC HTML rendering (independent of the XML parse).
SPOT = [("THR", "A", "female", "mean_score", 7.59), ("ID", "C", "all", "n_subjects", 2833),
        ("TDI", "B", "male", "p90_score", 39.25), ("DIS", "D", "female", "sd_score", 1.83),
        ("THR", "I", "male", "max_score", 9.0), ("ID", "I", "female", "p05_score", 2.0)]


def main():
    b1 = pd.read_csv(HERE / "behavior_1.csv")
    b2 = pd.read_csv(HERE / "behavior_2.csv")
    st = pd.read_csv(HERE / "stimuli.csv").set_index("Stimulus")
    checks, obs = [], []

    def check(name, ok, detail=""):
        checks.append({"check": name, "pass": bool(ok), "detail": detail})

    check("rows = 4 tests x 9 age groups x 3 sexes", len(b1) == 108 and not b1.duplicated(["Stimulus", "age_group", "sex"]).any(), f"{len(b1)}")
    vals = b1[["mean_score", "min_score", "max_score"] + PCT]
    hi = b1["Stimulus"].map(st["score_max"])
    out = [(r.Stimulus, r.age_group, r.sex, c) for r in b1.itertuples() for c in vals.columns
           if pd.notna(getattr(r, c)) and not (0 <= getattr(r, c) <= hi[r.Index])]
    check("all scores within the test range", not out, f"out of range: {out}")
    nonmono = []
    for r in b1.itertuples():
        seq = [getattr(r, c) for c in ["min_score"] + PCT + ["max_score"] if pd.notna(getattr(r, c))]
        if any(a > b + 1e-9 for a, b in zip(seq, seq[1:])):
            nonmono.append((r.Stimulus, r.age_group, r.sex, seq))
    check("min <= percentiles (non-decreasing) <= max", not nonmono, f"{nonmono}")
    meanok = ((b1.mean_score >= b1.min_score) & (b1.mean_score <= b1.max_score)).all()
    check("mean within [min, max]", meanok)
    w = b1.pivot_table(index=["Stimulus", "age_group"], columns="sex", values="n_subjects")
    nsum = (w["female"] + w["male"] == w["all"])
    mism = w[~nsum].reset_index()[["Stimulus", "age_group", "all", "female", "male"]].values.tolist()
    # Known source discrepancy: ID, group B: 759 + 645 = 1404 but N all = 1405 (as printed; kept).
    check("N female + N male = N all (except the one known source discrepancy)",
          mism == [["ID", "B", 1405.0, 759.0, 645.0]], f"mismatches [test, group, all, female, male]: {mism}")
    obs.append({"observation": "Table 1 ID group B: N female 759 + N male 645 = 1404, but N all = 1405 (kept as printed)."})
    p10 = b1[(b1.Stimulus == "TDI") & (b1.sex == "all")].set_index("age_group")["p10_score"]
    diffs = {g: [TEXT_P10_TDI[g], p10[g]] for g in TEXT_P10_TDI if abs(TEXT_P10_TDI[g] - p10[g]) > 0.051}
    check("TDI 10th percentile (all) matches Results text within rounding", not diffs, f"text vs table: {diffs}")
    spot = [(s, g, x, c, v, b1[(b1.Stimulus == s) & (b1.age_group == g) & (b1.sex == x)][c].iloc[0]) for s, g, x, c, v in SPOT]
    check("spot-check vs PMC HTML Table 1", all(abs(a[4] - a[5]) < 1e-9 for a in spot), f"{spot}")
    rowsum = b2[["pct_functional_anosmia", "pct_hyposmia", "pct_normosmia", "pct_supersmellers"]].sum(axis=1)
    # Four percentages rounded to 0.1 each; group F sums to 100.3 as printed.
    check("Table 2 rows sum to 100 +/- 0.3", ((rowsum - 100).abs() <= 0.3 + 1e-9).all(), f"{rowsum.round(2).tolist()}")
    nmax = b1[b1.sex == "all"].groupby("age_group")["n_subjects"].max()
    obs.append({"observation": "Per-test N is below the age-group size: not every subject did every subtest; TDI N is the number with all three.",
                "group_n_text": TEXT_GROUP_N, "max_test_n_table1": nmax.astype(int).to_dict(),
                "sum_group_n_text": sum(TEXT_GROUP_N.values())})
    obs.append({"observation": "Source cells blank in Table 1 (kept blank): age group I p50 DIS all; p95 DIS female, DIS male, TDI male. "
                               "Blanked by main.py: age group I p25 DIS all printed '69' (impossible on 0-16; adjacent p50 cell empty)."})
    rep = {"archive": "oleszkiewicz_2019", "checks": checks, "observations": obs, "all_pass": all(c["pass"] for c in checks)}
    (HERE / "qc_report.json").write_text(json.dumps(rep, indent=1, ensure_ascii=False, sort_keys=True, default=str) + "\n")
    for c in checks:
        print(c["pass"], c["check"], c["detail"][:300])


if __name__ == "__main__":
    main()
