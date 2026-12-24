#!/usr/bin/env python
"""Processing workflow for cook_2014 (n-butanol detection thresholds, Scentroid SM110C olfactometer).

Regenerates every [processed] file in manifest.toml from the [raw] workbook.
Deterministic; offline (molecules.csv is built from cids_cache.json, see build_cids_cache.py).

Raw: peerj-02-643-s001.xlsx (PeerJ 2:e643 Supplemental Information 1 "Raw data", CC-BY-4.0)
  Sheet "Phenotype Stat Data": 182 participants: SubjectID, Age, Sex, Ancestry, AvgScentroidPPB
    (n-butanol detection threshold in ppb, mean of three consecutive ascending-series tests).
  Sheet "Olfactory Genotypes": 6 SNP genotypes per participant. NOT exported: genotypes are not
    odor responses or demographics (STANDARDS §9); they remain only in the committed raw file.
  Sheet "Genotype Frequencies": population allele-frequency summary. Not exported.
"""
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
RAW = HERE / "peerj-02-643-s001.xlsx"
CACHE = HERE / "cids_cache.json"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")
SOURCE_NAME = "n-butanol"


def main():
    cache = json.loads(CACHE.read_text())
    cid = cache["lookups"][SOURCE_NAME]["cid"]
    assert cid is not None
    p = cache["properties"][str(cid)]

    molecules = pd.DataFrame([p]).set_index("CID")[["MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]

    # One stimulus: n-butanol in air, delivered by dynamic dilution (Scentroid SM110C, IDES SK5 kit).
    stimuli = pd.DataFrame({
        "Stimulus": [cid],
        "CID": [cid],
        "name": [SOURCE_NAME],
        "solvent": ["air"],
        "delivery": ["Scentroid SM110C dynamic olfactometer, birhinal, 15 dilution steps, 5.5-100 ppb"],
    }).set_index("Stimulus")

    ph = pd.read_excel(RAW, sheet_name="Phenotype Stat Data", dtype={"SubjectID": str})
    assert list(ph.columns) == ["SubjectID", "Age", "Sex", "Ancestry", "AvgScentroidPPB"], list(ph.columns)
    assert len(ph) == 182 and ph["SubjectID"].is_unique
    ph["SubjectID"] = ph["SubjectID"].str.strip()

    subjects = pd.DataFrame({
        "Subject": ph["SubjectID"],
        "age_years": ph["Age"].astype("Int64"),
        "sex": ph["Sex"].str.strip(),
        "ancestry": ph["Ancestry"].str.strip(),  # as released, incl. "Other (ineligible admixed)"
    }).sort_values("Subject", kind="mergesort").set_index("Subject")

    behavior = pd.DataFrame({
        "Stimulus": cid,
        "Subject": ph["SubjectID"],
        "threshold_ppb": ph["AvgScentroidPPB"].astype(float),  # mean of 3 tests, ppb (v/v) in air
    }).sort_values("Subject", kind="mergesort").set_index("Stimulus")

    molecules.to_csv(HERE / "molecules.csv", **CSV_KW)
    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)
    behavior.to_csv(HERE / "behavior_1.csv", **CSV_KW)


if __name__ == "__main__":
    main()
