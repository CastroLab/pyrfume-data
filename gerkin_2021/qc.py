#!/usr/bin/env python
"""QC for gerkin_2021: counts, ranges, paper reconciliation, raw spot checks -> qc_report.json."""
import json
from pathlib import Path

import pandas as pd

import main as M

HERE = Path(__file__).resolve().parent
checks = []


def check(name, ok, detail=""):
    checks.append({"check": name, "pass": bool(ok), "detail": str(detail)})


def main():
    raw = pd.read_csv(M.fetch_raw("data-clean.csv"), low_memory=False)
    raw.index = pd.RangeIndex(1, len(raw) + 1, name="Subject")
    st = pd.read_csv(HERE / "stimuli.csv", index_col=0)
    sb = pd.read_csv(HERE / "subjects.csv", index_col=0)
    b1 = pd.read_csv(HERE / "behavior_1.csv")
    b2 = pd.read_csv(HERE / "behavior_2.csv")

    check("raw_shape", raw.shape == (15747, 73), raw.shape)
    check("n_stimuli_21", len(st) == 21, len(st))
    check("n_subjects_15747", len(sb) == 15747, len(sb))
    n_vas = int(raw[[s for s, *_ in M.VAS_ITEMS]].notna().sum().sum())
    check("behavior_1_rows_equal_nonmissing_raw", len(b1) == n_vas, f"{len(b1)} vs {n_vas}")
    n_chk = int(raw[[s for s, *_ in M.CHECK_ITEMS]].notna().sum().sum())
    check("behavior_2_rows_equal_nonmissing_raw", len(b2) == n_chk, f"{len(b2)} vs {n_chk}")
    check("range_rating_0_100", b1["rating_0_100"].between(0, 100).all(),
          f"min {b1.rating_0_100.min()} max {b1.rating_0_100.max()}")
    check("ticked_boolean", set(b2["ticked"].unique()) <= {True, False})
    check("no_duplicate_stimulus_subject", not b1.duplicated(["Stimulus", "Subject"]).any()
          and not b2.duplicated(["Stimulus", "Subject"]).any())

    # Privacy
    ids = set(raw["UniqueID"])
    hits = sum(int(t[c].astype(str).isin(ids).sum()) for t in (sb.reset_index(), b1, b2, st.reset_index())
               for c in t.columns)
    check("privacy_no_uniqueid_values", hits == 0, f"{hits} cells equal a source UniqueID")
    check("privacy_no_id_columns", not {"UniqueID", "id", "Test_Name"} & set(sb.columns))
    small = {c: int(sb[c].value_counts().min()) for c in ("country_of_residence", "survey_language")}
    check("privacy_k_min_10", all(v >= 10 for v in small.values()), small)
    check("age_whole_years", (sb["age_years"].dropna() % 1 == 0).all(),
          f"range {sb.age_years.min()}-{sb.age_years.max()}")

    # Paper reconciliation (abstract)
    vc = sb["covid_status"].value_counts().to_dict()
    check("paper_n_c19pos_4148", vc.get("C19+ (lab test positive)") == 4148, vc)
    check("paper_n_c19neg_546", vc.get("C19- (lab test negative)") == 546, vc)
    w = b1.pivot(index="Subject", columns="Stimulus", values="rating_0_100")
    d = w["smell_during_illness"] - w["smell_before_illness"]
    for lab, m, s in [("C19+ (lab test positive)", -82.5, 27.2), ("C19- (lab test negative)", -59.8, 37.7)]:
        x = d[sb["covid_status"] == lab]
        check(f"paper_smell_change_{lab[:4]}", abs(x.mean() - m) < 0.1 and abs(x.std() - s) < 0.1,
              f"archive {x.mean():.1f} +/- {x.std():.1f}, paper {m} +/- {s}")

    # Spot checks vs raw
    for name, t, val, items in [("behavior_1", b1, "rating_0_100", M.VAS_ITEMS),
                                ("behavior_2", b2, "ticked", M.CHECK_ITEMS)]:
        src = {i: s for s, i, *_ in items}
        ok, det = True, []
        for _, r in t.sample(5, random_state=0).iterrows():
            rv = raw.loc[r.Subject, src[r.Stimulus]]
            rv = bool(rv) if name == "behavior_2" else rv
            ok &= rv == r[val]
            det.append(f"{r.Stimulus}/{r.Subject}: archive {r[val]} raw {rv}")
        check(f"spot_{name}", ok, "; ".join(det))
    ok, det = True, []
    for s, r in sb.sample(5, random_state=0).iterrows():
        a = r.age_years == int(raw.loc[s, "Age"] // 1)
        b = r.onset_day_of_year_2020 == raw.loc[s, "Onset_day"]
        c = bool(r.symptoms_fever) == bool(raw.loc[s, "Symptoms_fever"])
        ok &= a and b and c
        det.append(f"{s}: age {r.age_years}/{raw.loc[s, 'Age']:.2f} onset {r.onset_day_of_year_2020}/"
                   f"{raw.loc[s, 'Onset_day']} fever {r.symptoms_fever}/{raw.loc[s, 'Symptoms_fever']}")
    check("spot_subjects", ok, "; ".join(det))

    rep = {"archive": "gerkin_2021", "n_checks": len(checks), "n_pass": sum(c["pass"] for c in checks),
           "checks": checks}
    (HERE / "qc_report.json").write_text(json.dumps(rep, indent=1, ensure_ascii=False) + "\n")
    print(json.dumps({k: rep[k] for k in ("n_checks", "n_pass")}))
    for c in checks:
        if not c["pass"]:
            print("FAIL", c)


if __name__ == "__main__":
    main()
