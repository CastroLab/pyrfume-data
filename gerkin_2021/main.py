#!/usr/bin/env python
"""Processing workflow for gerkin_2021 (GCCR002, Gerkin et al. 2021, Chem Senses 46:bjaa081).

Regenerates every [processed] file in manifest.toml from three remote raw files in the
GitHub repository GCCR/GCCR002 (pinned commit). They are NOT committed here because they carry
the source's non-random respondent IDs (UniqueID = survey-language form + response number)
and form names; see manifest `extra`.

Raw files are downloaded once into a cache outside the archive
(env PYRFUME_RAW_CACHE, default ~/.cache/pyrfume-data/gerkin_2021/) and their sha256 is verified.
Deterministic; no PubChem access (no molecular stimuli).

There is no physical odor stimulus in this survey: a "stimulus" is a rated survey item
(e.g. smell_during_illness), see stimuli.csv `stimulus_type`.
"""
import hashlib
import json
import os
import urllib.request
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

BASE = "https://raw.githubusercontent.com/GCCR/GCCR002/d717674e3b86c3c7c314af05ea44497abc88a622/data/processed/"
RAW = {
    "data-clean.csv": "c31933b68b7d61fdab4f5bd0992f47a9bded3bb495800dd4e3a6d5fd637f5412",
    "targets.json": "4a877d5df864fb653062ede1167159960d213f04d809ef393f1abca31a26ab8f",
    "country-of-residence.csv": "9b4f1424bc0e57a7b48d754e59dffb976cc0a7c03beec7ede9f3504b14047389",
}
K_MIN = 10  # categories (country, survey language) given by fewer respondents are blanked


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch_raw(name):
    cache = Path(os.environ.get("PYRFUME_RAW_CACHE",
                                Path.home() / ".cache" / "pyrfume-data" / "gerkin_2021"))
    cache.mkdir(parents=True, exist_ok=True)
    path = cache / name
    if not path.exists():
        urllib.request.urlretrieve(BASE + name, path)
    digest = sha256(path)
    if digest != RAW[name]:
        raise RuntimeError(f"{path}: sha256 {digest} != expected {RAW[name]}")
    return path


# (source column, Stimulus id, modality, timepoint); VAS 0-100 self-rated ability
VAS_ITEMS = [
    ("Smell_before_illness", "smell_before_illness", "smell", "before illness"),
    ("Smell_during_illness", "smell_during_illness", "smell", "during illness"),
    ("Smell_after_illness", "smell_after_illness", "smell", "after illness"),
    ("Taste_before_illness", "taste_before_illness", "taste", "before illness"),
    ("Taste_during_illness", "taste_during_illness", "taste", "during illness"),
    ("Taste_after_illness", "taste_after_illness", "taste", "after illness"),
    ("Chemesthesis_before_illness", "chemesthesis_before_illness", "chemesthesis", "before illness"),
    ("Chemesthesis_during_illness", "chemesthesis_during_illness", "chemesthesis", "during illness"),
    ("Chemesthesis_after_illness", "chemesthesis_after_illness", "chemesthesis", "after illness"),
    ("Blocked_nose_before_illness", "blocked_nose_before_illness", "nasal blockage", "before illness"),
    ("Blocked_nose_during_illness", "blocked_nose_during_illness", "nasal blockage", "during illness"),
    ("Blocked_nose_after_illness", "blocked_nose_after_illness", "nasal blockage", "after illness"),
]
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

# Derived columns of data-clean.csv that are simple differences of the VAS items
# (e.g. Smell_change_illness = during - before); not re-released, recompute from behavior_1.
DERIVED = ["Smell_change_illness", "Smell_recovery_illness", "Blocked_nose_change_illness",
           "Blocked_nose_recovery_illness", "Taste_change_illness", "Taste_recovery_illness",
           "Chemesthesis_change_illness", "Chemesthesis_recovery_illness"]
# Dropped for privacy / no content: non-random IDs and survey form names (timestamped).
DROP = ["UniqueID", "id", "Test_Name"]

GENDER = {"F": "female", "M": "male", "2.0": "other", "3.0": "prefer not to say"}  # codes as GCCR001
# COVID status classes of the paper (targets.json; mutually exclusive, cover every respondent)
STATUS = {"lab-covid": "C19+ (lab test positive)", "non-covid": "C19- (lab test negative)",
          "clinical-covid": "C19+ (clinical assessment)", "unknown-covid": "unknown (not tested)"}
# Other diagnosis / recovery / sex sets in targets.json, released as boolean flags
FLAG_SETS = ["bacterial", "viral", "other", "resp-recovery", "full-resp-recovery", "recovery-data"]


def snake(c):
    c = c.lower().replace("/", "_").replace("(", "").replace(")", "").replace("'", "")
    c = c.replace("-", "_").replace(" ", "_")
    while "__" in c:
        c = c.replace("__", "_")
    return c.strip("_")


def as_bool(s):
    out = s.map({0.0: False, 1.0: True})
    bad = s.notna() & out.isna()
    if bad.any():
        raise ValueError(f"{s.name}: non-0/1 values {s[bad].unique()[:5]}")
    return out.astype("boolean")


def k_floor(s, k=K_MIN):
    counts = s.value_counts()
    return s.where(s.map(counts).fillna(0) >= k)


def long_table(df, items, value):
    cols = [s for s, *_ in items]
    ids = [i for _, i, *_ in items]
    t = df[cols].rename(columns=dict(zip(cols, ids))).stack().dropna()
    t = t.rename(value).reset_index().rename(columns={"level_1": "Stimulus"})
    t["Stimulus"] = pd.Categorical(t["Stimulus"], ids)
    t = t.sort_values(["Stimulus", "Subject"])[["Stimulus", "Subject", value]]
    t["Stimulus"] = t["Stimulus"].astype(str)
    return t.set_index("Stimulus")


def main():
    raw = pd.read_csv(fetch_raw("data-clean.csv"), low_memory=False)
    assert raw.shape == (15747, 73), raw.shape
    assert (raw["UniqueID"] == raw["id"]).all() and raw["UniqueID"].is_unique
    targets = json.loads(fetch_raw("targets.json").read_text())
    country = pd.read_csv(fetch_raw("country-of-residence.csv")).set_index("UniqueID")["Country_of_Residence"]

    raw.index = pd.RangeIndex(1, len(raw) + 1, name="Subject")  # new sequential IDs, source row order
    uid = raw["UniqueID"]

    # 1. Stimuli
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

    # 2. Measurements
    b1 = long_table(raw, VAS_ITEMS, "rating_0_100")
    assert b1["rating_0_100"].between(0, 100).all()
    b2 = long_table(raw, CHECK_ITEMS, "ticked")
    assert set(b2["ticked"].unique()) <= {0.0, 1.0}
    b2["ticked"] = b2["ticked"].map({0.0: False, 1.0: True})

    # 3. Subjects
    subj = pd.DataFrame(index=raw.index)
    # survey language = alphabetic part of UniqueID (e.g. 'English_1776' -> English)
    subj["survey_language"] = k_floor(uid.str.replace(r"[\d_]", "", regex=True))
    subj["gccr_survey_version"] = raw["GCCR"].astype("Int64")
    subj["gender"] = raw["Gender"].map(GENDER)
    assert subj["gender"].notna().all()
    # Age in the source has day resolution; floored to whole years (privacy generalisation)
    subj["age_years"] = raw["Age"].floordiv(1).astype("Int64")
    subj["country_of_residence"] = k_floor(uid.map(country))
    status = pd.Series(pd.NA, index=raw.index, dtype="object")
    for key, label in STATUS.items():
        m = uid.isin(targets[key])
        assert status[m].isna().all(), f"{key} overlaps another status"
        status[m] = label
    assert status.notna().all()
    subj["covid_status"] = status
    for key in FLAG_SETS:
        subj["diagnosis_" + snake(key) if key in ("bacterial", "viral", "other") else snake(key)] = \
            uid.isin(targets[key])
    subj["onset_day_of_year_2020"] = raw["Onset_day"]
    subj["completion_day_of_year_2020"] = raw["Completion_day"]
    subj["days_since_onset"] = raw["Days_since_onset"]
    subj["recovery_code"] = raw["Recovery_y/n"].astype("Int64")
    subj["referred_to_survey_code"] = raw["Referred_to_survey"].astype("Int64")
    # Source imputed missing smoking answers as 0.5 (gccr002.fill_impute); restore to blank
    for src, dst in [("Combustible_cigarette_use", "combustible_cigarette_use"),
                     ("E-cigarette_use", "e_cigarette_use")]:
        assert set(raw[src].unique()) <= {0.0, 0.5, 1.0}
        subj[dst] = as_bool(raw[src].where(raw[src] != 0.5))
    subj["cigarettes_per_day"] = raw["Combustible_cigarette_frequency"].astype("Int64")
    subj["ecigarette_days_last_30"] = raw["E-cigarette_30_day_frequency"].astype("Int64")
    handled = {"GCCR", "Gender", "Age", "Onset_day", "Completion_day", "Days_since_onset",
               "Recovery_y/n", "Referred_to_survey", "Combustible_cigarette_use", "E-cigarette_use",
               "Combustible_cigarette_frequency", "E-cigarette_30_day_frequency"}
    used = {s for s, *_ in VAS_ITEMS} | {s for s, *_ in CHECK_ITEMS}
    for c in raw.columns:
        if c in used or c in handled or c in DERIVED or c in DROP:
            continue
        subj[snake(c)] = as_bool(raw[c])
    assert subj.columns.is_unique

    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    subj.to_csv(HERE / "subjects.csv", **CSV_KW)
    b1.to_csv(HERE / "behavior_1.csv", **CSV_KW)
    b2.to_csv(HERE / "behavior_2.csv", **CSV_KW)


if __name__ == "__main__":
    main()
