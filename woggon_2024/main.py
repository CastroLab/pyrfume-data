#!/usr/bin/env python
"""Processing workflow for woggon_2024 (Zenodo 13909675, "Smell the stress").

Regenerates every [processed] file in manifest.toml from the committed raw CSVs.
Deterministic and offline (no molecules: the stimuli are human axillary sweat samples).

Source design (Zenodo description + statistical_analysis.R):
- 60 odour donors (vp01-vp60; 30 'w' women, 30 'm' men) wore axillary pads during a social-stress
  protocol. Each donor's pad is one stimulus.
- 40 raters (data_retestreliability.csv: rater 01-40, Geschlecht 0 = men, 1 = women per the R
  script comments) each smelled 15 glasses twice (run 1, run 2) and rated intensity, valence
  (pleasantness) and stress on 0-100 visual analogue scales (Figure1_visual_analogue_scales.png).
- complete_data.csv holds, per donor, Int_1..Int_20 / Val_1..Val_20 / Str_1..Str_20 = 10 raters x
  2 runs in consecutive pairs (columns 2k-1, 2k = run 1, run 2 of the k-th rater of that donor).
  This pairing is verified below against data_retestreliability.csv (which has Int_1/Int_2 = runs
  for each rater x glass) and against data_ICC_Sex.csv (same values split by rater sex).
- complete_data.csv does not name the raters. We link each donor x rater-slot pair to a rater x
  glass row of data_retestreliability.csv by matching all six values (Int, Val, Str for both
  runs). 592/600 match exactly. The other 8 differ in exactly one of the six values between the
  two source files (transcription differences); they are linked by the unique one-value-different
  candidate, or by elimination when only one unmatched row remains. `rater_link` records the
  method. Ratings are always taken from complete_data.csv (the file the authors' ICC analysis
  used); the 8 differing values are listed in qc_report.json by qc.py.
"""
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
CSV_KW = dict(lineterminator="\n", encoding="utf-8")
SCALES = {"Int": "intensity_0_100", "Val": "pleasantness_0_100", "Str": "stress_0_100"}
PAIR_COLS = ["Int_1", "Int_2", "Val_1", "Val_2", "Str_1", "Str_2"]


def load():
    donors = pd.read_csv(HERE / "complete_data.csv", sep=";", decimal=",")
    icc = pd.read_csv(HERE / "data_ICC_Sex.csv", sep=";")
    retest = pd.read_csv(HERE / "data_retestreliability.csv", sep=";", dtype={"VP_Glas": str})
    return donors, icc, retest


def donor_pairs(donors):
    """One row per donor x rater slot (1-10): the six ratings of that rater for that donor."""
    rows = []
    for _, d in donors.iterrows():
        for k in range(1, 11):
            a, b = 2 * k - 1, 2 * k
            row = {"Stimulus": d["ID"], "rater_slot": k}
            for p in SCALES:
                row[f"{p}_1"] = d[f"{p}_{a}"]
                row[f"{p}_2"] = d[f"{p}_{b}"]
            rows.append(row)
    return pd.DataFrame(rows)


def link_raters(pairs, retest):
    """Attach rater and glass from data_retestreliability.csv (see module docstring)."""
    retest = retest.copy()
    retest[["rater", "glass"]] = retest["VP_Glas"].str.split("_", expand=True).astype(int)
    key = lambda df: df[PAIR_COLS].astype(float).fillna(-1.0).apply(tuple, axis=1)
    pairs, retest = pairs.copy(), retest.copy()
    pairs["_k"], retest["_k"] = key(pairs), key(retest)
    assert not pairs["_k"].duplicated().any() and not retest["_k"].duplicated().any()
    exact = dict(zip(retest["_k"], retest.index))
    link = {}  # pairs index -> (retest index, method)
    for i, k in pairs["_k"].items():
        if k in exact:
            link[i] = (exact[k], "exact")
    used = {j for j, _ in link.values()}
    left = [i for i in pairs.index if i not in link]
    right = [j for j in retest.index if j not in used]
    R = retest.loc[right, PAIR_COLS].astype(float).fillna(-1.0)
    for i in left:
        v = pairs.loc[i, PAIR_COLS].astype(float).fillna(-1.0)
        ndiff = (R.sub(v, axis=1) != 0).sum(axis=1)
        cands = ndiff[ndiff == 1].index.tolist()
        if len(cands) == 1:
            link[i] = (cands[0], "one_value_differs")
            R = R.drop(cands[0])
    left = [i for i in pairs.index if i not in link]
    if len(left) == 1 and len(R) == 1:  # last remaining pair: link by elimination
        link[left[0]] = (R.index[0], "elimination")
    assert len(link) == len(pairs) and len({j for j, _ in link.values()}) == len(retest)
    pairs["rater"] = [int(retest.loc[link[i][0], "rater"]) for i in pairs.index]
    pairs["glass"] = [int(retest.loc[link[i][0], "glass"]) for i in pairs.index]
    pairs["rater_link"] = [link[i][1] for i in pairs.index]
    return pairs.drop(columns="_k"), retest


def _neq(a, b):
    return not (pd.isna(a) and pd.isna(b)) and (pd.isna(a) or pd.isna(b) or float(a) != float(b))


def conflicts(b1, retest, icc, st):
    """Per row: which other source file(s) give a different value for any of the three scales.

    The archived values are always those of complete_data.csv; this column only flags the 24 of
    3,600 values where data_ICC_Sex.csv and/or data_retestreliability.csv (same ratings, other
    layout) disagree, so users can exclude or check them.
    """
    rt = retest.set_index(["rater", "glass"])
    rater_sex = retest.drop_duplicates("rater").set_index("rater")["Geschlecht"].map({0: "m", 1: "w"})
    # ICC_Sex: per donor, ratings of female (w) / male (m) raters, left-packed, in rater-slot order, run 1 then 2
    pos = {}
    for (stim, sx), g in b1.assign(_sx=b1["rater"].map(rater_sex)).sort_values(["rater_slot", "run"]).groupby(["Stimulus", "_sx"]):
        for k, idx in enumerate(zip(g["rater"], g["run"]), start=1):
            pos[(stim,) + idx] = (sx, k)
    iccx = icc.set_index("ID")
    out = []
    for _, r in b1.iterrows():
        tags = []
        if any(_neq(r[col], rt.loc[(r["rater"], r["glass"]), f"{p}_{r['run']}"]) for p, col in SCALES.items()):
            tags.append("data_retestreliability")
        sx, k = pos[(r["Stimulus"], r["rater"], r["run"])]
        if any(_neq(r[col], iccx.loc[r["Stimulus"], f"{p}_{sx}_{k}"]) for p, col in SCALES.items()):
            tags.append("data_ICC_Sex")
        out.append(";".join(tags))
    return out


def main():
    donors, icc, retest = load()
    sex = {"w": "female", "m": "male"}

    # Stimuli: one axillary sweat pad per donor; donor attributes exactly as released.
    st = pd.DataFrame({
        "Stimulus": donors["ID"],
        "name": "axillary sweat pad of donor " + donors["ID"],
        "stimulus_type": "human body odour (axillary sweat collected on pads during a social-stress protocol)",
        "donor_sex": donors["Geschlecht"].map(sex),
        "donor_age_years": donors["Alter"],
        "donor_group": donors["Gruppe"],  # 's' / 'x' as in source; not defined in the release
        "donor_HGSHS": donors["HGSHS"],   # column 'HGSHS' as released (0-10)
        "donor_suggestibility": donors["Sugg"],
    }).set_index("Stimulus").sort_index()
    assert st["donor_sex"].notna().all()

    # Ratings, long form: Stimulus x rater x run.
    pairs, retest = link_raters(donor_pairs(donors), retest)
    long = []
    for run in (1, 2):
        part = pairs[["Stimulus", "rater", "rater_slot", "glass", "rater_link"]].copy()
        part.insert(2, "run", run)
        for p, col in SCALES.items():
            part[col] = pairs[f"{p}_{run}"].astype("Int64")  # integers 0-100 in source
        long.append(part)
    b1 = pd.concat(long, ignore_index=True)
    b1["values_differ_in"] = conflicts(b1, retest, icc, st)
    b1 = b1.rename(columns={"rater": "Subject"})
    b1 = b1[["Stimulus", "Subject", "run", "intensity_0_100", "pleasantness_0_100", "stress_0_100",
             "rater_slot", "glass", "rater_link", "values_differ_in"]]
    b1 = b1.sort_values(["Stimulus", "Subject", "run"]).set_index("Stimulus")

    # Raters: sex only (as released; Geschlecht 0 = men, 1 = women per the R script comments).
    rs = retest.drop_duplicates("rater").set_index("rater")["Geschlecht"]
    assert retest.groupby("rater")["Geschlecht"].nunique().max() == 1
    sj = pd.DataFrame({"Subject": rs.index, "sex": rs.map({0: "male", 1: "female"}).values,
                       "raw_Geschlecht": rs.values}).set_index("Subject").sort_index()

    # Donor measurements recorded during the stress protocol (not odour responses): long form.
    meas = []
    for c in donors.columns:
        if c.startswith(("VAS_", "Adrenalin_", "Cortisol_")):
            m, t = c.split("_")
            measure = {"VAS": "donor_vas", "Adrenalin": "adrenaline", "Cortisol": "cortisol"}[m]
        elif c.endswith("_HR"):
            measure, t = "heart_rate", c[: -len("_HR")]
        else:
            continue
        meas.append(pd.DataFrame({"Stimulus": donors["ID"], "measure": measure, "timepoint": t,
                                  "value_source_units": donors[c].astype(float), "raw_column": c}))
    p1 = pd.concat(meas)
    p1 = p1[p1["value_source_units"].notna()]
    p1 = p1.sort_values(["Stimulus", "measure", "raw_column"]).set_index("Stimulus")

    st.to_csv(HERE / "stimuli.csv", **CSV_KW)
    sj.to_csv(HERE / "subjects.csv", **CSV_KW)
    b1.to_csv(HERE / "behavior_1.csv", **CSV_KW)
    p1.to_csv(HERE / "physiology_1.csv", **CSV_KW)


if __name__ == "__main__":
    main()
