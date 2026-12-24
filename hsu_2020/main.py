#!/usr/bin/env python
"""Processing workflow for hsu_2020 (Smell Pittsburgh citizen odor reports, Hsu et al. 2020, ACM TiiS).

Regenerates every [processed] file in manifest.toml from the remote raw file
dataset/v2.2/smell_raw.csv of GitHub CMU-CREATE-Lab/smell-pittsburgh-prediction (pinned commit).
The raw file is NOT committed here because it contains free text (smell_description,
feelings_symptoms, additional_comments), zipcodes and fine (skewed) coordinates; see manifest `extra`.

The raw file is downloaded once into a cache outside the archive
(env PYRFUME_RAW_CACHE, default ~/.cache/pyrfume-data/hsu_2020/) and its sha256 is verified.
Deterministic; no PubChem access (no molecular stimuli).

There is no controlled odor stimulus: every report rates the ambient odor at the reporter's
location, so stimuli.csv has a single row, Stimulus = ambient_odor_report.

Privacy transformations (all in code below):
- free-text columns are never written; only boolean keyword flags derived from them
  (fixed, documented regular expressions) are released;
- zipcode is dropped;
- skewed latitude/longitude are generalised to a 0.1 degree grid (cell centre); cells with
  fewer than K_MIN reports are blanked.
"""
import hashlib
import os
import urllib.request
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

RAW_NAME = "smell_raw.csv"
RAW_URL = ("https://raw.githubusercontent.com/CMU-CREATE-Lab/smell-pittsburgh-prediction/"
           "417b289f7db0e3f9ad9359e95b606bf487c91aef/dataset/v2.2/smell_raw.csv")
RAW_SHA256 = "8f805931d176b3e069cf98e442784c495d6ac103b1fa3bde9e7bc5ed54293e81"
K_MIN = 10
MAX_ROWS_PER_FILE = 200000  # split by report year if the table grows (each file must stay <= 50 MB)

# smell_value labels as shown in the Smell Pittsburgh app
# (smell-pittsburgh-rails app/assets/javascripts/CustomMapMarker.js, smell_value_to_text)
SMELL_VALUE_TEXT = {1: "Just fine!", 2: "Barely noticeable", 3: "Definitely noticeable",
                    4: "It's getting pretty bad", 5: "About as bad as it gets!"}

# Keyword flags over smell_description (case-insensitive regex; True if the pattern matches).
# The vocabulary is ours, built from the most frequent descriptions; it is not the source's.
DESC_KEYWORDS = {
    "sulfur_rotten_egg": r"sul(?:f|ph)|sulfer|rotten[\s-]*eggs?|\beggs?\b|h2s|hydrogen sul",
    "industrial": r"industr|\bcoke\b|coking|steel|\bmill\b|refiner|factory|clairton|\bplant\b",
    "woodsmoke": r"wood[\s-]*smoke|wood[\s-]*burning|fireplace|campfire|bonfire|fire[\s-]*pit",
    "smoke": r"smok",
    "burning": r"\bburn",
    "chemical": r"chemic|solvent|\bpaint|ammonia|chlorine|bleach",
    "acrid": r"acrid|pungent|bitter",
    "sewage": r"sewage|sewer|septic|manure|feces|\bpoop",
    "gas": r"\bgas\b|natural[\s-]*gas|propane|methane|mercaptan",
    "exhaust_diesel": r"diesel|exhaust|fumes",
    "tar_asphalt": r"\btar\b|asphalt|creosote|naphthalene|moth[\s-]*ball",
    "garbage_rot": r"garbage|trash|landfill|rotting|dumpster|decay",
    "plastic_rubber": r"plastic|rubber|\btires?\b",
    "metallic": r"metal",
    "coal": r"\bcoal\b",
    "skunk_cannabis": r"skunk|marijuana|cannabis|\bweed\b",
}
# Keyword flags over feelings_symptoms
SYMPTOM_KEYWORDS = {
    "headache": r"head[\s-]*ache|migraine",
    "throat": r"throat",
    "eye": r"\beyes?\b|eye[\s-]*irrit|watery",
    "nose_sinus": r"\bnose\b|nasal|sinus",
    "nausea": r"nause|vomit|sick to",
    "cough": r"cough",
    "breathing": r"breath|asthma|wheez|lung|chest",
    "dizziness": r"dizz|light[\s-]*headed",
}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch_raw():
    cache = Path(os.environ.get("PYRFUME_RAW_CACHE",
                                Path.home() / ".cache" / "pyrfume-data" / "hsu_2020"))
    cache.mkdir(parents=True, exist_ok=True)
    path = cache / RAW_NAME
    if not path.exists():
        urllib.request.urlretrieve(RAW_URL, path)
    digest = sha256(path)
    if digest != RAW_SHA256:
        raise RuntimeError(f"{path}: sha256 {digest} != expected {RAW_SHA256}")
    return path


def keyword_flags(text, patterns, prefix):
    """Boolean flags per pattern; blank (missing) where the free-text field is empty."""
    t = text.fillna("").str.strip()
    present = t != ""
    out = pd.DataFrame(index=text.index)
    for key, pat in patterns.items():
        out[f"{prefix}{key}"] = t.str.contains(pat, case=False, regex=True).astype("boolean").where(present)
    return present, out


def main():
    raw = pd.read_csv(fetch_raw())
    assert list(raw.columns) == ["EpochTime", "skewed_latitude", "skewed_longitude", "smell_value",
                                 "smell_description", "feelings_symptoms", "additional_comments",
                                 "zipcode"], list(raw.columns)
    assert len(raw) == 116100
    assert raw["EpochTime"].is_monotonic_increasing
    assert raw["smell_value"].isin(list(SMELL_VALUE_TEXT)).all()

    # 1. Stimuli: one pseudo-stimulus
    stimuli = pd.DataFrame([dict(Stimulus="ambient_odor_report", stimulus_type="ambient odor report",
                                 description=("Citizen report of the outdoor odor experienced at the "
                                              "reporter's location in the Pittsburgh region (Smell Pittsburgh app); "
                                              "no controlled stimulus"))]).set_index("Stimulus")

    # 2. Reports
    t = pd.to_datetime(raw["EpochTime"], unit="s", utc=True)
    rep = pd.DataFrame({"Stimulus": "ambient_odor_report",
                        "report": range(1, len(raw) + 1),  # sequential, source (time) order
                        "time_utc": t.dt.strftime("%Y-%m-%dT%H:%M:%SZ"),
                        "smell_value_1_5": raw["smell_value"].astype(int),
                        "smell_value_label": raw["smell_value"].map(SMELL_VALUE_TEXT)})
    lat = (raw["skewed_latitude"] * 10).round().div(10)
    lon = (raw["skewed_longitude"] * 10).round().div(10)
    cell = lat.map("{:.1f}".format) + "," + lon.map("{:.1f}".format)
    keep = cell.map(cell.value_counts()) >= K_MIN
    rep["grid_lat_0p1deg"] = lat.where(keep).map(lambda v: f"{v:.1f}" if pd.notna(v) else "")
    rep["grid_lon_0p1deg"] = lon.where(keep).map(lambda v: f"{v:.1f}" if pd.notna(v) else "")
    has_desc, desc = keyword_flags(raw["smell_description"], DESC_KEYWORDS, "desc_")
    has_symp, symp = keyword_flags(raw["feelings_symptoms"], SYMPTOM_KEYWORDS, "symptom_")
    rep["has_smell_description"] = has_desc
    rep = pd.concat([rep, desc], axis=1)
    rep["has_symptoms_text"] = has_symp
    rep = pd.concat([rep, symp], axis=1)
    rep["has_additional_comments"] = raw["additional_comments"].fillna("").str.strip() != ""
    year = t.dt.year

    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    # Split by report year into behavior_1..N; consecutive years are grouped while a file
    # stays <= MAX_ROWS_PER_FILE rows (manifest lists the year range of each file).
    groups, cur, n = [], [], 0
    for y, cnt in year.value_counts().sort_index().items():
        if cur and n + cnt > MAX_ROWS_PER_FILE:
            groups.append(cur)
            cur, n = [], 0
        cur.append(y)
        n += cnt
    groups.append(cur)
    for old in HERE.glob("behavior_*.csv"):
        old.unlink()
    for i, years in enumerate(groups, 1):
        part = rep[year.isin(years)].set_index("Stimulus")
        part.to_csv(HERE / f"behavior_{i}.csv", **CSV_KW)
        print(f"behavior_{i}.csv: years {years[0]}-{years[-1]}, {len(part)} rows")


if __name__ == "__main__":
    main()
