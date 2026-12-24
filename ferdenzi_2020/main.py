#!/usr/bin/env python
"""Processing workflow for ferdenzi_2020 (Zenodo 10.5281/zenodo.3676952).

Human body-odour samples (axilla and head) from 32 donors (16 female, 16 male) were smelled by
33 raters (17 female, 16 male), each rating the 16 donors of the opposite sex. Per sample: attractiveness
and intensity on continuous 0-100 scales (OdorRatings.xlsx) and a choice of any of 22 odour-quality
descriptors (OdorQualitativeDescriptors.xlsx). Data for Ferdenzi et al. 2020, Phil. Trans. R. Soc. B
375:20190268 (doi 10.1098/rstb.2019.0268).

Regenerates every [processed] file in manifest.toml from the two raw workbooks ("Raw data" sheets).
Deterministic, offline. Stimuli are human body odours: no molecules, no PubChem lookups.
"""
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

SITE = {"Axilla": "axilla", "Head": "head"}
SEX = {"f": "female", "m": "male"}
# Donor code prefixes, from the Readme sheet of OdorQualitativeDescriptors.xlsx:
# "f: female pill users / fo: female non-pill users with natural ovulation / m: males"
DONOR_GROUP = {"f": ("female", "pill user"), "fo": ("female", "non-pill user, natural ovulation"), "m": ("male", "")}
RATER_GROUP = {"M": "", "F-Pill": "pill user", "F-NoPill": "non-pill user"}


def stimulus_id(donor, site):
    return f"{donor}_{SITE[site]}"


def main():
    rat = pd.read_excel(HERE / "OdorRatings.xlsx", sheet_name="Raw data")
    des = pd.read_excel(HERE / "OdorQualitativeDescriptors.xlsx", sheet_name="Raw data")
    rat["Question"] = rat["Question"].str.strip()  # source has a trailing space in "Attractiveness "
    for df in (rat, des):
        df["Stimulus"] = [stimulus_id(d, s) for d, s in zip(df["Donor"], df["StimType"])]

    # ---- stimuli.csv: one row per (donor, body site) ------------------------------------------
    st = rat[["Stimulus", "Donor", "StimType"]].drop_duplicates()
    assert set(st["Stimulus"]) == set(des["Stimulus"])
    prefix = st["Donor"].str.split("-").str[0]
    stimuli = pd.DataFrame({
        "Stimulus": st["Stimulus"],
        "name": [f"body odour, {SITE[s]}, donor {d}" for d, s in zip(st["Donor"], st["StimType"])],
        "donor": st["Donor"],
        "body_site": st["StimType"].map(SITE),
        "donor_sex": prefix.map(lambda p: DONOR_GROUP[p][0]),
        "donor_contraception": prefix.map(lambda p: DONOR_GROUP[p][1]),
    })
    # blank (not "") for male donors, for whom the field does not apply
    stimuli["donor_contraception"] = stimuli["donor_contraception"].replace("", pd.NA)
    stimuli = stimuli.set_index("Stimulus").sort_index()

    # ---- subjects.csv: raters, demographics exactly as released -------------------------------
    sj = pd.concat([rat, des])[["RaterNumber", "RaterAge", "RaterSex", "RaterSexPill"]].drop_duplicates()
    assert sj["RaterNumber"].is_unique, "rater demographics differ between workbooks"
    subjects = pd.DataFrame({
        "Subject": sj["RaterNumber"],
        "age_years": sj["RaterAge"],
        "sex": sj["RaterSex"].map(SEX),
        "contraception": sj["RaterSexPill"].map(RATER_GROUP).replace("", pd.NA),
        "raw_RaterSexPill": sj["RaterSexPill"],
    }).set_index("Subject").sort_index()

    # ---- behavior_1.csv: attractiveness and intensity, one row per stimulus x rater ------------
    # Source: cursor position 0-700 rescaled by the authors to 0-100 (Readme sheet). 28 responses are
    # blank in the source and stay blank.
    assert not rat.duplicated(["Stimulus", "RaterNumber", "Question"]).any()
    b1 = (rat.set_index(["Stimulus", "RaterNumber", "Question"])["Response(0-100)"]
          .unstack("Question").reindex(columns=["Attractiveness", "Intensity"]).sort_index())
    b1.columns = ["attractiveness_0_100", "intensity_0_100"]
    b1.columns.name = None
    b1.index.names = ["Stimulus", "Subject"]
    b1 = b1.reset_index().set_index("Stimulus")

    # ---- behavior_2.csv: descriptor choices, long form (stimulus x rater x descriptor) ---------
    # "value 1 is used when a descriptor was chosen" (Readme); blank = not chosen -> False.
    dcols = [c for c in des.columns if c[:2].isdigit() and c[2] == "."]
    assert len(dcols) == 22
    vals = set(pd.unique(des[dcols].values.ravel()))
    assert {v for v in vals if pd.notna(v)} == {1}, vals
    long = des.melt(id_vars=["Stimulus", "RaterNumber"], value_vars=dcols, var_name="raw_descriptor", value_name="v")
    b2 = pd.DataFrame({
        "Stimulus": long["Stimulus"],
        "Subject": long["RaterNumber"],
        "descriptor": long["raw_descriptor"].str.split(".", n=1).str[1].str.strip().str.lower(),
        "selected": long["v"].eq(1),
        "raw_descriptor": long["raw_descriptor"],
    })
    b2 = b2.sort_values(["Stimulus", "Subject", "raw_descriptor"], kind="mergesort").set_index("Stimulus")

    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)
    b1.to_csv(HERE / "behavior_1.csv", **CSV_KW)
    b2.to_csv(HERE / "behavior_2.csv", **CSV_KW)


if __name__ == "__main__":
    main()
