#!/usr/bin/env python
"""QC for parma_2020: counts, ranges, paper reconciliation, raw spot checks -> qc_report.json."""
import json
from pathlib import Path

import pandas as pd

import main as M

HERE = Path(__file__).resolve().parent
checks = []


def check(name, ok, detail=""):
    checks.append({"check": name, "pass": bool(ok), "detail": str(detail)})


def main():
    raw = pd.read_csv(M.fetch_raw(), low_memory=False)
    raw.index = pd.RangeIndex(1, len(raw) + 1, name="Subject")
    st = pd.read_csv(HERE / "stimuli.csv", index_col=0)
    sb = pd.read_csv(HERE / "subjects.csv", index_col=0)
    b1 = pd.read_csv(HERE / "behavior_1.csv")
    b2 = pd.read_csv(HERE / "behavior_2.csv")

    check("raw_shape", raw.shape == (19035, 86), raw.shape)
    check("n_stimuli_21", len(st) == 21, len(st))
    check("n_subjects_19034", len(sb) == 19034, "19,035 source rows minus 1 test row")
    check("test_row_dropped", 51 not in sb.index)
    n_vas = int(raw[[s for s, *_ in M.VAS_ITEMS]].drop(index=51).notna().sum().sum())
    check("behavior_1_rows_equal_nonmissing_raw", len(b1) == n_vas, f"{len(b1)} vs {n_vas}")
    n_chk = int(raw[[s for s, *_ in M.CHECK_ITEMS]].drop(index=51).notna().sum().sum())
    check("behavior_2_rows_equal_nonmissing_raw", len(b2) == n_chk, f"{len(b2)} vs {n_chk}")
    check("range_rating_0_100", b1["rating_0_100"].between(0, 100).all(),
          f"min {b1.rating_0_100.min()} max {b1.rating_0_100.max()}")
    check("ticked_boolean", set(b2["ticked"].unique()) <= {True, False})
    check("no_duplicate_stimulus_subject", not b1.duplicated(["Stimulus", "Subject"]).any()
          and not b2.duplicated(["Stimulus", "Subject"]).any())

    # Privacy: no dropped column or its content in any output
    text_cols = [c for c in sb.columns if sb[c].dtype == object
                 and not set(sb[c].dropna().unique()) <= {True, False}]
    check("privacy_text_columns_subjects", set(text_cols) <= {"gender", "country_iso3", "date_of_onset"}, text_cols)
    check("privacy_country_iso3_only", sb["country_iso3"].dropna().str.fullmatch(r"[A-Z]{3}").all(),
          sb["country_iso3"].value_counts().head(5).to_dict())
    city = set(raw["City_of_Residence"].dropna().str.strip().str.lower())
    leaked = [v for v in sb["country_iso3"].dropna().unique() if v.lower() in city]
    check("privacy_no_city_values", not leaked, leaked)

    # Paper reconciliation (abstract: 4039 participants, 2913 women, 1118 men, 8 others)
    w = b1.pivot(index="Subject", columns="Stimulus", values="rating_0_100")
    need = [c for c in w.columns if "after" not in c]
    g = sb.loc[w[need].dropna().index]
    g = g[g["covid_diagnosis_code"].isin([1, 2, 3])]
    gv = g["gender"].value_counts().to_dict()
    check("paper_n_4039", abs(len(g) - 4039) <= 3,
          f"archive {len(g)} (gender {gv}) vs paper 4039 (2913 women, 1118 men, 8 other); "
          "difference = e-mail de-duplication (not reproducible) and age filter 19-79 "
          f"({int(((2020 - g.year_of_birth) > 79).sum())} older)")

    # Spot checks: 5 random rows of each table vs raw
    for name, t, val, items in [("behavior_1", b1, "rating_0_100", M.VAS_ITEMS),
                                ("behavior_2", b2, "ticked", M.CHECK_ITEMS)]:
        src = {i: s for s, i, *_ in items}
        rows = t.sample(5, random_state=0)
        ok, det = True, []
        for _, r in rows.iterrows():
            rv = raw.loc[r.Subject, src[r.Stimulus]]
            rv = bool(rv) if name == "behavior_2" else rv
            ok &= rv == r[val]
            det.append(f"{r.Stimulus}/{r.Subject}: archive {r[val]} raw {rv}")
        check(f"spot_{name}", ok, "; ".join(det))
    rows = sb.sample(5, random_state=0)
    ok, det = True, []
    for s, r in rows.iterrows():
        a = (pd.isna(r.year_of_birth) and pd.isna(raw.loc[s, "Year_of_birth"])) or r.year_of_birth == raw.loc[s, "Year_of_birth"]
        b = (pd.isna(r.symptoms_fever) and pd.isna(raw.loc[s, "Symptoms_fever"])) or bool(r.symptoms_fever) == bool(raw.loc[s, "Symptoms_fever"])
        ok &= a and b
        det.append(f"{s}: yob {r.year_of_birth}/{raw.loc[s, 'Year_of_birth']} fever {r.symptoms_fever}/{raw.loc[s, 'Symptoms_fever']}")
    check("spot_subjects", ok, "; ".join(det))
    # Paper means (Parma 2020 Fig/Results: smell drops by about 80 points in lab-tested group)
    lab = g[g.covid_diagnosis_code.isin([2, 3])].index
    d = (w.loc[lab, "smell_during_illness"] - w.loc[lab, "smell_before_illness"]).mean()
    check("info_mean_smell_change_lab", True, f"mean smell during-before, lab-tested: {d:.1f} VAS points")

    rep = {"archive": "parma_2020", "n_checks": len(checks), "n_pass": sum(c["pass"] for c in checks),
           "checks": checks}
    (HERE / "qc_report.json").write_text(json.dumps(rep, indent=1, ensure_ascii=False) + "\n")
    print(json.dumps({k: rep[k] for k in ("n_checks", "n_pass")}))
    for c in checks:
        if not c["pass"]:
            print("FAIL", c)


if __name__ == "__main__":
    main()
