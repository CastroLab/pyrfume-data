#!/usr/bin/env python
"""Processing workflow for li_2024.

Li J, ..., Mollenhauer B, Schlossmacher MG (2024). Development of a Simplified Smell Test to
Identify Patients with Typical Parkinson's as Informed by Multiple Cohorts, Machine Learning and
External Validation. medRxiv 10.1101/2024.08.09.24311696. Data: Zenodo 10.5281/zenodo.13323913.

Three cohorts, item-level smell identification responses:
  Ottawa (UPSIT, 40 items, correct flag + selected option), PROBE (UPSIT, correct flag only),
  DeNoPa (Sniffin' Sticks identification, 16 items, 3 visits; correct flag + sparse selected option).

Regenerates every [processed] file from the raw CSVs. Deterministic, offline, no PubChem (the
source names items only by number, so there are no molecules).
"""
import hashlib
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

RAW = {
    "Ottawa_cut.csv": "4d44d33b98a04540e83c530153a4b6def12228e62ce0410a9ef21b95d77464b6",
    "PROBE_cut.csv": "8425fd8802a4dff58a105bafcc7312b275943ede4c8401e9792e79024aa99e6e",
    "DeNoPa_cut.csv": "6e42289fcdf35d350e25ad4ae2e9c586d97e223e6308cbaf1e002ee0387de8e0",
}
COHORT_TEST = {"Ottawa": "UPSIT", "PROBE": "UPSIT", "DeNoPa": "SST_ID"}
# Visit labels: 'BL' (Ottawa, PROBE) and 'baseline' (DeNoPa) both mean the baseline visit
# (data dictionary: "Study visit"); harmonised to 'baseline'. 48FU / 72FU = follow-up months.
VISIT = {"BL": "baseline", "baseline": "baseline", "48FU": "followup_48_months", "72FU": "followup_72_months"}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load(name):
    p = HERE / name
    assert sha256(p) == RAW[name], f"sha256 mismatch for {name}"
    df = pd.read_csv(p, index_col=0)  # first column is an unnamed row number
    df["cohort"] = name.split("_")[0]
    return df


def item_cols(df, prefix):
    return sorted(c for c in df.columns if c.startswith(prefix) and c.endswith(".B"))


def stimuli_table():
    rows = []
    for i in range(1, 41):
        rows.append(dict(Stimulus=f"UPSIT_{i:02d}", test="UPSIT", item_number=i,
                         stimulus_type="UPSIT item (microencapsulated odorant, scratch-and-sniff)",
                         score_min=0, score_max=1))
    for i in range(1, 17):
        rows.append(dict(Stimulus=f"SST_ID_{i:02d}", test="Sniffin' Sticks identification", item_number=i,
                         stimulus_type="Sniffin' Sticks identification pen", score_min=0, score_max=1))
    rows += [
        dict(Stimulus="UPSIT_total", test="UPSIT", item_number=pd.NA, stimulus_type="UPSIT total score",
             score_min=0, score_max=40),
        dict(Stimulus="SST_ID_total", test="Sniffin' Sticks identification", item_number=pd.NA,
             stimulus_type="Sniffin' Sticks identification total score", score_min=0, score_max=16),
        dict(Stimulus="SST_TH", test="Sniffin' Sticks threshold", item_number=pd.NA,
             stimulus_type="Sniffin' Sticks threshold score", score_min=0, score_max=16),
        dict(Stimulus="SST_DS", test="Sniffin' Sticks discrimination", item_number=pd.NA,
             stimulus_type="Sniffin' Sticks discrimination score", score_min=0, score_max=16),
    ]
    st = pd.DataFrame(rows).set_index("Stimulus")
    st["item_number"] = st["item_number"].astype("Int64")
    return st


def main():
    cohorts = [load(n) for n in RAW]

    # Subjects: mock IDs from the source; demographics exactly as released (sex; group/diagnosis).
    subj = []
    for df in cohorts:
        # last_month ("Follow-up time", months; DeNoPa only) is constant per subject, so it is a
        # subject attribute (total follow-up of that participant), not a per-visit value.
        cols = (["ID", "cohort", "group", "diagnosis"] + (["diagnosis_final"] if "diagnosis_final" in df else [])
                + ["sex"] + (["last_month"] if "last_month" in df else []))
        s = df[cols].drop_duplicates()
        assert s["ID"].is_unique, "group/diagnosis/sex must be constant per subject"
        subj.append(s)
    subjects = pd.concat(subj).rename(columns={"ID": "Subject", "group": "diagnosis_group",
                                               "last_month": "followup_time_months"})
    subjects["followup_time_months"] = subjects["followup_time_months"].astype("Int64")
    subjects["sex"] = subjects["sex"].str.lower()
    subjects = subjects.set_index("Subject").sort_index()

    # behavior_1: item-level responses, long form.
    long = []
    for df in cohorts:
        test = COHORT_TEST[df["cohort"].iloc[0]]
        prefix = "UPSIT." if test == "UPSIT" else "SS.ID."
        bcols = item_cols(df, prefix)
        assert len(bcols) == (40 if test == "UPSIT" else 16)
        # DeNoPa visits with nMissing == 16 have all items coded 0 and SST.ID blank: the test was
        # not done, so 0 here means 'missing', not 'incorrect' (data dictionary: nMissing =
        # "Number of missing responses of SST-ID"). Those visits are dropped from behavior_1.
        if "nMissing" in df:
            df = df[df["nMissing"] != 16]
        for b in bcols:
            n = int(b.split(".")[-2])
            m = b[:-2] + ".M"
            part = pd.DataFrame({
                "Stimulus": f"{'UPSIT' if test == 'UPSIT' else 'SST_ID'}_{n:02d}",
                "Subject": df["ID"],
                "visit": df["EVENT_ID"].map(VISIT),
                "correct": df[b].map({1: True, 0: False}),
                "selected_option": df[m].astype("Int64") if m in df else pd.Series(pd.NA, index=df.index, dtype="Int64"),
            })
            long.append(part)
    b1 = pd.concat(long)
    assert b1["visit"].notna().all() and b1["correct"].notna().all()
    b1 = b1.sort_values(["Stimulus", "Subject", "visit"]).set_index("Stimulus")

    # behavior_2: per-visit test scores as released.
    rows = []
    for df in cohorts:
        base = pd.DataFrame({"Subject": df["ID"], "visit": df["EVENT_ID"].map(VISIT), "age_group_years": df["age_cat"]})
        if "UPSIT" in df:
            rows.append(base.assign(Stimulus="UPSIT_total", score=df["UPSIT"], percentile=df["UPSIT_percentile"],
                                    olfaction_category=df["olfaction"].str.lower(), n_missing_items=pd.NA))
        else:
            rows.append(base.assign(Stimulus="SST_ID_total", score=df["SST.ID"], percentile=df["SST.ID.percentile"],
                                    olfaction_category=df["olfaction"].str.lower(), n_missing_items=df["nMissing"]))
            for st, col in (("SST_TH", "SST.TH"), ("SST_DS", "SST.DS")):
                sub = base.assign(Stimulus=st, score=df[col], percentile=pd.NA, olfaction_category=pd.NA, n_missing_items=pd.NA)
                rows.append(sub[df[col].notna()])  # TH/DS were not done at every visit
    b2 = pd.concat(rows)
    b2["n_missing_items"] = b2["n_missing_items"].astype("Int64")
    b2["percentile"] = pd.to_numeric(b2["percentile"])
    b2 = b2[["Stimulus", "Subject", "visit", "age_group_years", "score", "percentile",
             "olfaction_category", "n_missing_items"]]
    b2 = b2.sort_values(["Stimulus", "Subject", "visit"]).set_index("Stimulus")

    stimuli_table().to_csv(HERE / "stimuli.csv", **CSV_KW)
    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)
    b1.to_csv(HERE / "behavior_1.csv", **CSV_KW)
    b2.to_csv(HERE / "behavior_2.csv", **CSV_KW)


if __name__ == "__main__":
    main()
