#!/usr/bin/env python
"""Processing workflow for gilbert_2018.

Gilbert AN, DiVerdi JA (2018). Consumer perceptions of strain differences in Cannabis aroma.
PLoS ONE 13(2): e0192247. doi:10.1371/journal.pone.0192247. Data: S1 Table (CC-BY-4.0 article).

61 untrained consumers smelled 13 retail Cannabis flower samples (11 strains; G13 and Durban Poison
bought twice) and checked which of 48 odor descriptors applied (CATA, 0 = absent, 1 = present), and
rated potency and interest (0-10) and the expected price (USD 2-22 per gram).
Regenerates every [processed] file from 'S1 Table.xlsx'. Deterministic, offline, no PubChem.
"""
import hashlib
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
CSV_KW = dict(lineterminator="\n", encoding="utf-8")
RAW = "S1 Table.xlsx"
SHA = "5f779303730ab5c09e08d90f05706af96196225b4a49a3c6221513e378bc2544"


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    assert sha256(HERE / RAW) == SHA, "sha256 mismatch"
    key = pd.read_excel(HERE / RAW, sheet_name="coding key", header=None)
    ratings = pd.read_excel(HERE / RAW, sheet_name="sample ratings")
    demo = pd.read_excel(HERE / RAW, sheet_name="subject demographics")

    # Stimuli: strain names and 3-digit sample codes from the coding key (columns 3-4, rows 1-13)
    st = key.iloc[1:14, [4, 3]].copy()
    st.columns = ["Stimulus", "sample_label"]
    st["Stimulus"] = st["Stimulus"].astype(int)
    st["sample_label"] = st["sample_label"].str.strip()
    # Strain = label without the purchase suffix ("G13-1", "Durban Poison - 2" -> two purchases of one strain)
    st["strain"] = st["sample_label"].str.replace(r"\s*-\s*\d$", "", regex=True)
    st["stimulus_type"] = "dried Cannabis flower, retail sample"
    st = st.sort_values("Stimulus").set_index("Stimulus")
    assert len(st) == 13 and st["strain"].nunique() == 11

    # Subjects: the source's sequence number (1-61) is used as Subject. The source's random 6-digit
    # 'Subject ID Number' is only a linking key; it stays in the raw file and is not repeated here.
    demo = demo.rename(columns={"Subject ID Number": "sid", "Sequence Number": "seq"})
    sid2subj = dict(zip(demo["sid"], demo["seq"].astype(int)))
    subjects = pd.DataFrame({
        "Subject": demo["seq"].astype(int),
        "age_years": demo["Age"].astype(int),
        "sex": demo["Sex"].map({1: "male", 2: "female"}),
        "has_bought_cannabis": demo["Bought"].map({1: True, 0: False}),
        "has_used_cannabis": demo["Used"].map({1: True, 0: False}),
    }).sort_values("Subject").set_index("Subject")
    assert subjects.notna().all().all()

    ratings["Subject"] = ratings["Subject"].map(sid2subj)
    assert ratings["Subject"].notna().all()
    descriptors = [c for c in ratings.columns if c not in ("Subject", "Sample", "POTENCY", "INTEREST", "PRICE")]
    assert len(descriptors) == 48

    # behavior_1: CATA descriptor endorsements, long form (wide in the source)
    long = ratings.melt(id_vars=["Sample", "Subject"], value_vars=descriptors, var_name="raw_descriptor", value_name="v")
    assert set(long["v"].unique()) <= {0, 1}
    long["descriptor"] = long["raw_descriptor"].str.strip().str.lower()
    long["present"] = long["v"].astype(bool)
    b1 = long.rename(columns={"Sample": "Stimulus"})[["Stimulus", "Subject", "descriptor", "present", "raw_descriptor"]]
    b1 = b1.sort_values(["Stimulus", "Subject", "descriptor"]).set_index("Stimulus")

    # behavior_2: potency / interest (11-point 0-10 scales) and expected price (USD per gram)
    b2 = ratings.rename(columns={"Sample": "Stimulus", "POTENCY": "potency_0_10", "INTEREST": "interest_0_10",
                                 "PRICE": "expected_price_usd_per_g"})[["Stimulus", "Subject", "potency_0_10", "interest_0_10", "expected_price_usd_per_g"]]
    b2 = b2.sort_values(["Stimulus", "Subject"]).set_index("Stimulus")

    st.to_csv(HERE / "stimuli.csv", **CSV_KW)
    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)
    b1.to_csv(HERE / "behavior_1.csv", **CSV_KW)
    b2.to_csv(HERE / "behavior_2.csv", **CSV_KW)


if __name__ == "__main__":
    main()
