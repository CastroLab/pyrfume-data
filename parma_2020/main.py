#!/usr/bin/env python
"""Processing workflow for parma_2020 (GCCR001 wave-1 survey, Parma et al. 2020, Chem Senses).

Regenerates every [processed] file in manifest.toml from the remote raw file
Covid_Results_GCCR001.csv (GitHub GCCR/GCCR001, pinned commit), which is NOT committed here
because it contains free-text comments and city of residence (privacy, see manifest `extra`).

The raw file is downloaded once into a cache outside the archive
(env PYRFUME_RAW_CACHE, default ~/.cache/pyrfume-data/parma_2020/) and its sha256 is verified.
Deterministic; no PubChem access (no molecular stimuli).

There is no physical odor stimulus in this survey: a "stimulus" is a rated survey item
(e.g. smell_before_illness), see stimuli.csv `stimulus_type`.
"""
import hashlib
import os
import urllib.request
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

RAW_NAME = "Covid_Results_GCCR001.csv"
RAW_URL = ("https://raw.githubusercontent.com/GCCR/GCCR001/"
           "e54b5ea7cf363e3cd363263a001da6d74333f035/analysis/paper/Covid_Results_GCCR001.csv")
RAW_SHA256 = "0ee3d8f983d3eab45964affb82370f5f5419b008547a1bfc67a1061b26b06ca4"
RAW_SIZE = 7211793


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch_raw():
    cache = Path(os.environ.get("PYRFUME_RAW_CACHE",
                                Path.home() / ".cache" / "pyrfume-data" / "parma_2020"))
    cache.mkdir(parents=True, exist_ok=True)
    path = cache / RAW_NAME
    if not path.exists():
        urllib.request.urlretrieve(RAW_URL, path)
    digest = sha256(path)
    if digest != RAW_SHA256:
        raise RuntimeError(f"{path}: sha256 {digest} != expected {RAW_SHA256}")
    return path


# ---- Columns dropped for privacy (free text, city). Never written to any output. ----
DROP_PRIVACY = [
    "City_of_Residence",
    "COVID_diagnosis_COMMENTS",
    "Comment_-_symptom_progression",
    "Comment_-_treatments",
    "Comment_-_changes_in_smell",
    "Comment_-_changes_in_taste",
    "Comment_-_changes_in_chemesthesis",
    "Comment_-_Smell/taste_changes_food_open_end",
    "Comment_-_Anything_else_smell__taste__flavor",
    "Comment_-_prior_other_conditions",
    "Other_medications",
    "Other_info_-_open_end",
]

# ---- Rated items (stimuli). VAS 0-100 ability ratings. ----
# (source column, Stimulus id, modality, timepoint)
VAS_ITEMS = [
    ("Smell_before_illness", "smell_before_illness", "smell", "before illness"),
    ("Smell_during_illness", "smell_during_illness", "smell", "during illness"),
    ("Smell_after_illness", "smell_after_illness", "smell", "after illness"),
    ("Taste_before_illness", "taste_before_illness", "taste", "before illness"),
    ("Taste_during_illness", "taste_during_illness", "taste", "during illness"),
    ("Taste_after_illness", "taste_after_illness", "taste", "after illness"),
    # source spells the 'before' column 'Chemethesis' (sic)
    ("Chemethesis_before_illness", "chemesthesis_before_illness", "chemesthesis", "before illness"),
    ("Chemesthesis_during_illness", "chemesthesis_during_illness", "chemesthesis", "during illness"),
    ("Chemesthesis_after_illness", "chemesthesis_after_illness", "chemesthesis", "after illness"),
    ("Blocked_nose_before_illness", "blocked_nose_before_illness", "nasal blockage", "before illness"),
    ("Blocked_nose_during_illness", "blocked_nose_during_illness", "nasal blockage", "during illness"),
    ("Blocked_nose_after_illness", "blocked_nose_after_illness", "nasal blockage", "after illness"),
]

# ---- Rated items (stimuli). Check-all-that-apply items, 1 = ticked, 0 = not ticked. ----
CHECK_ITEMS = [
    ("Changes_in_smell_i_cannot_smell_at_all_/_smells_smell_less_strong_than_they_did_before",
     "smell_change_loss", "smell"),
    ("Changes_in_smell_smells_smell_different_than_they_did_before_(the_quality_of_smell_has_changed)",
     "smell_change_quality_parosmia", "smell"),
    ("Changes_in_smell_i_can_smell_things_that_aren't_there_(for_example_i_smell_burning_when_nothing_is_on_fire)",
     "smell_change_phantom_phantosmia", "smell"),
    ("Changes_in_smell_sense_of_smell_fluctuates_(comes_and_goes)", "smell_change_fluctuates", "smell"),
    ("Changes_in_basic_tastes_sweet", "taste_change_sweet", "taste"),
    ("Changes_in_basic_tastes_salty", "taste_change_salty", "taste"),
    ("Changes_in_basic_tastes_sour", "taste_change_sour", "taste"),
    ("Changes_in_basic_tastes_bitter", "taste_change_bitter", "taste"),
    ("Changes_in_basic_tastes_savory/umami", "taste_change_savory_umami", "taste"),
]

GENDER = {0: "female", 1: "male", 2: "other", 3: "prefer not to say"}  # per analysis_GCCR001.Rmd recode()

# Country_of_Residence is free text (547 distinct spellings after case folding, some are cities).
# Only spellings given by >= 10 respondents that unambiguously name a country (or, for 'bergamo',
# an Italian province) are mapped to ISO 3166-1 alpha-3; everything else is left blank so that
# rare free-text entries are not redistributed. 'wayne' (a US county or town, ambiguous) is blank.
COUNTRY_ISO3 = {
    "france": "FRA", "francia": "FRA", "frankreich": "FRA", "allemagne": "DEU",
    "italia": "ITA", "italy": "ITA", "italien": "ITA", "bergamo": "ITA",
    "united states": "USA", "usa": "USA", "us": "USA", "united states of america": "USA",
    "uk": "GBR", "united kingdom": "GBR", "england": "GBR", "scotland": "GBR", "royaume uni": "GBR",
    "belgique": "BEL", "belgium": "BEL",
    "suisse": "CHE", "switzerland": "CHE", "svizzera": "CHE", "schweiz": "CHE",
    "canada": "CAN", "deutschland": "DEU", "germany": "DEU",
    "españa": "ESP", "espagne": "ESP", "spain": "ESP", "spagna": "ESP",
    "österreich": "AUT", "austria": "AUT",
    "netherlands": "NLD", "the netherlands": "NLD", "nederland": "NLD",
    "sweden": "SWE", "sverige": "SWE", "new zealand": "NZL", "argentina": "ARG",
    "türkiye": "TUR", "australia": "AUS", "ireland": "IRL", "iran": "IRN", "norge": "NOR",
    "ecuador": "ECU", "日本": "JPN", "israel": "ISR", "brazil": "BRA",
}


def as_bool(s):
    """0/1 float column -> nullable boolean (blank when missing)."""
    out = s.map({0.0: False, 1.0: True})
    bad = s.notna() & out.isna()
    if bad.any():
        raise ValueError(f"{s.name}: non-0/1 values {s[bad].unique()[:5]}")
    return out.astype("boolean")


def snake(c):
    c = c.lower().replace("/", "_").replace("(", "").replace(")", "").replace("'", "")
    c = c.replace("-", "_").replace(" ", "_")
    while "__" in c:
        c = c.replace("__", "_")
    return c.strip("_")


def main():
    raw = pd.read_csv(fetch_raw(), low_memory=False)
    assert raw.shape == (19035, 86), raw.shape
    raw.index = pd.RangeIndex(1, len(raw) + 1, name="Subject")  # Subject = 1-based row number in source

    # Manual correction: source row 51 is a test submission (its free-text fields read
    # "TEST DELETE RESPONSES", "test delete data", "TEST. DELETE"); dropped.
    assert raw.loc[51, "Comment_-_Smell/taste_changes_food_open_end"] == "TEST DELETE RESPONSES"
    raw = raw.drop(index=51)

    raw = raw.drop(columns=DROP_PRIVACY)

    # 1. Stimuli = rated survey items
    rows = []
    for src, sid, modality, timepoint in VAS_ITEMS:
        rows.append(dict(Stimulus=sid, stimulus_type="survey question (self-rated ability)",
                         modality=modality, timepoint=timepoint,
                         response_scale="visual analog scale 0-100", source_column=src))
    for src, sid, modality in CHECK_ITEMS:
        rows.append(dict(Stimulus=sid, stimulus_type="survey question (check-all-that-apply change)",
                         modality=modality, timepoint="during illness",
                         response_scale="ticked / not ticked", source_column=src))
    stimuli = pd.DataFrame(rows).set_index("Stimulus")

    # 2. behavior_1: VAS ratings, long form
    vas = raw[[s for s, *_ in VAS_ITEMS]].rename(columns={s: i for s, i, *_ in VAS_ITEMS})
    b1 = vas.stack().dropna().rename("rating_0_100").reset_index().rename(columns={"level_1": "Stimulus"})
    b1["Stimulus"] = pd.Categorical(b1["Stimulus"], [i for _, i, *_ in VAS_ITEMS])
    b1 = b1.sort_values(["Stimulus", "Subject"])[["Stimulus", "Subject", "rating_0_100"]]
    b1["Stimulus"] = b1["Stimulus"].astype(str)
    assert b1["rating_0_100"].between(0, 100).all()
    b1 = b1.set_index("Stimulus")

    # 3. behavior_2: check-all-that-apply items, long form
    chk = raw[[s for s, *_ in CHECK_ITEMS]].rename(columns={s: i for s, i, _ in CHECK_ITEMS})
    b2 = chk.stack().dropna().rename("ticked").reset_index().rename(columns={"level_1": "Stimulus"})
    assert set(b2["ticked"].unique()) <= {0.0, 1.0}
    b2["ticked"] = b2["ticked"].map({0.0: False, 1.0: True})
    b2["Stimulus"] = pd.Categorical(b2["Stimulus"], [i for _, i, _ in CHECK_ITEMS])
    b2 = b2.sort_values(["Stimulus", "Subject"])[["Stimulus", "Subject", "ticked"]]
    b2["Stimulus"] = b2["Stimulus"].astype(str)
    b2 = b2.set_index("Stimulus")

    # 4. Subjects: demographics, diagnosis, symptoms, history as released (codes documented in manifest)
    used = {s for s, *_ in VAS_ITEMS} | {s for s, *_ in CHECK_ITEMS}
    subj = pd.DataFrame(index=raw.index)
    subj["year_of_birth"] = raw["Year_of_birth"].astype("Int64")
    subj["gender"] = raw["Gender"].map(GENDER)
    country = raw["Country_of_Residence"].str.strip().str.lower().str.replace(r"\s+", " ", regex=True)
    subj["country_iso3"] = country.map(COUNTRY_ISO3)
    subj["respiratory_illness"] = as_bool(raw["Respiratory_Illness_y/n"])
    subj["date_of_onset"] = pd.to_datetime(raw["Date_of_onset"], format="%m/%d/%y").dt.strftime("%Y-%m-%d")
    subj["covid_diagnosis_code"] = raw["COVID_diagnosis"].astype("Int64")
    subj["recovery_code"] = raw["Recovery_y/n"].astype("Int64")
    subj["referred_to_survey_code"] = raw["Referred_to_survey"].astype("Int64")
    subj["cigarettes_per_day"] = raw["Combustible_cigarette_frequency"].astype("Int64")
    subj["ecigarette_days_last_30"] = raw["E-cigarette_30_day_frequency"].astype("Int64")
    handled = {"Year_of_birth", "Gender", "Country_of_Residence", "Respiratory_Illness_y/n",
               "Date_of_onset", "COVID_diagnosis", "Recovery_y/n", "Referred_to_survey",
               "Combustible_cigarette_frequency", "E-cigarette_30_day_frequency"}
    for c in raw.columns:
        if c in used or c in handled:
            continue
        subj[snake(c)] = as_bool(raw[c])
    assert set(raw.columns) == used | handled | {c for c in raw.columns if c not in used | handled}
    assert subj.columns.is_unique

    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    subj.to_csv(HERE / "subjects.csv", **CSV_KW)
    b1.to_csv(HERE / "behavior_1.csv", **CSV_KW)
    b2.to_csv(HERE / "behavior_2.csv", **CSV_KW)


if __name__ == "__main__":
    main()
